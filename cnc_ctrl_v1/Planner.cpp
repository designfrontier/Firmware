/*This file is part of the Maslow Control Software.
    The Maslow Control Software is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
    Maslow Control Software is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.
    You should have received a copy of the GNU General Public License
    along with the Maslow Control Software.  If not, see <http://www.gnu.org/licenses/>.

    Copyright 2014-2023 Bar Smith*/

// The main loop queues lines with plannerLine(); plannerTick() runs in the timer
// interrupt and moves the setpoint along them, one LOOPINTERVAL at a time.

#include "Maslow.h"
#include <util/atomic.h>

struct planBlock {
    float x, y, z;          // end point, mm
    float length;           // mm
    float nominalSpeed;     // mm/s
    float maxEntrySqr;      // (mm/s)^2, from the junction with the block before
    float entrySqr;         // (mm/s)^2, only ever raised while queued
    long  line;             // the N of the line that queued it, 0 if un-numbered
};

static planBlock blocks[PLANNER_BLOCKS];
static volatile byte head = 0;  // next free block, advanced by plannerLine()
static volatile byte tail = 0;  // block being executed, advanced by plannerTick()

static float plannedX, plannedY, plannedZ;
static float lastUnitX, lastUnitY, lastUnitZ, lastNominal;

static float speed;             // mm/s
static float progress;          // mm into blocks[tail]
static float startX, startY, startZ;

static byte nextIndex(byte i){ return (i + 1) % PLANNER_BLOCKS; }

static byte previousIndex(byte i){ return (i + PLANNER_BLOCKS - 1) % PLANNER_BLOCKS; }

bool plannerBusy(){
    return head != tail;
}

bool plannerHeld(){
    if (bit_isfalse(sys.pause, PAUSE_FLAG_FEED_HOLD)){return false;}
    bool stopped;
    ATOMIC_BLOCK(ATOMIC_RESTORESTATE){
        stopped = speed == 0;
    }
    return stopped;
}

static void attachAxes(){
    leftAxis.attach();
    rightAxis.attach();
    if (sysSettings.zAxisAttached){
        zAxis.attach();
    }
}

void plannerReset(){
    ATOMIC_BLOCK(ATOMIC_RESTORESTATE){
        tail = head;
    }
}

void plannerDrain(){
    while (plannerBusy()){
        execSystemRealtime();
        if (sys.stop){return;}
    }
}

static void syncIfIdle(){
    if (plannerBusy()){return;}
    plannedX = startX = sys.xPosition;
    plannedY = startY = sys.yPosition;
    plannedZ = startZ = zAxis.setpoint();
    speed    = 0;
    progress = 0;
}

void plannerPosition(float* x, float* y, float* z){
    syncIfIdle();
    *x = plannedX;
    *y = plannedY;
    *z = plannedZ;
}

static void recalculate(){
    // Reverse pass: each entry speed must still be able to slow to the next one
    float nextEntrySqr = 0;
    byte executing = tail;
    for (byte i = previousIndex(head); i != executing; i = previousIndex(i)){
        planBlock* block = &blocks[i];
        float entrySqr = min(block->maxEntrySqr, nextEntrySqr + 2*sysSettings.acceleration*block->length);
        ATOMIC_BLOCK(ATOMIC_RESTORESTATE){
            block->entrySqr = entrySqr;
        }
        nextEntrySqr = entrySqr;
    }
}

void plannerLine(const float& x, const float& y, const float& z, float MMPerMin){
    syncIfIdle();
    float dx     = x - plannedX;
    float dy     = y - plannedY;
    float dz     = z - plannedZ;
    float length = sqrt(sq(dx) + sq(dy) + sq(dz));
    if (length < 0.001){return;}

    float nominal = constrain(MMPerMin, 1, sysSettings.maxFeed) / 60.0;
    float zMax    = sysSettings.maxZRPM * abs(zAxis.getPitch()) / 60.0;
    if (nominal * fabs(dz) > zMax * length){
        nominal = zMax * length / fabs(dz);
    }
    float unitX = dx / length;
    float unitY = dy / length;
    float unitZ = dz / length;

    float maxEntrySqr = 0;
    if (plannerBusy()){
        float cosTheta = -(unitX*lastUnitX + unitY*lastUnitY + unitZ*lastUnitZ);
        if (cosTheta < -0.999999){
            maxEntrySqr = sq(nominal);
        }
        else if (cosTheta < 0.999999){
            float sinHalf = sqrt(0.5*(1.0 - cosTheta));
            maxEntrySqr   = sysSettings.acceleration*sysSettings.junctionDeviation*sinHalf/(1.0 - sinHalf);
        }
        maxEntrySqr = min(maxEntrySqr, min(sq(nominal), sq(lastNominal)));
    }

    attachAxes();

    while (nextIndex(head) == tail){
        execSystemRealtime();
        if (sys.stop){return;}
    }

    SIM_MARK(SIM_PLAN_START);
    planBlock* block    = &blocks[head];
    block->x            = x;
    block->y            = y;
    block->z            = z;
    block->length       = length;
    block->nominalSpeed = nominal;
    block->maxEntrySqr  = maxEntrySqr;
    block->entrySqr     = 0;
    block->line         = lineInProgress;
    ATOMIC_BLOCK(ATOMIC_RESTORESTATE){
        head = nextIndex(head);
    }

    plannedX    = x;
    plannedY    = y;
    plannedZ    = z;
    lastUnitX   = unitX;
    lastUnitY   = unitY;
    lastUnitZ   = unitZ;
    lastNominal = nominal;
    recalculate();
    SIM_MARK(SIM_PLAN_END);
}

void plannerReport(long* line, byte* queued){
    ATOMIC_BLOCK(ATOMIC_RESTORESTATE){
        *queued = (head + PLANNER_BLOCKS - tail) % PLANNER_BLOCKS;
        *line   = *queued ? blocks[tail].line : lineInProgress;
    }
}

void plannerTick(){
    if (sys.stop){
        tail = head;
        return;
    }
    if (!plannerBusy()){return;}
    // Writing the axes would keep them from detaching while held
    if (bit_istrue(sys.pause, PAUSE_FLAG_FEED_HOLD) && speed == 0){return;}
    SIM_MARK(SIM_STEP_START);

    const float dt = LOOPINTERVAL / 1000000.0;
    bool flowing     = speed > 0;  // no feed-forward on the jump to where the last move left the setpoint
    planBlock* block = &blocks[tail];
    byte next        = nextIndex(tail);
    float exitSqr    = (next == head) ? 0 : blocks[next].entrySqr;
    float remaining  = block->length - progress;

    // The fastest speed that can still slow to exitSqr after moving one tick at it
    float brake = sqrt(sq(sysSettings.acceleration*dt) + exitSqr + 2*sysSettings.acceleration*remaining) - sysSettings.acceleration*dt;
    speed       = bit_istrue(sys.pause, PAUSE_FLAG_FEED_HOLD) ? max(speed - sysSettings.acceleration*dt, 0)
                                                                  : min(speed + sysSettings.acceleration*dt, block->nominalSpeed);
    speed       = min(speed, brake);
    float step  = speed*dt;

    while (step >= remaining - 0.00001){
        step    -= remaining;
        startX   = block->x;
        startY   = block->y;
        startZ   = block->z;
        progress = 0;
        tail     = next;
        if (tail == head){
            speed = 0;
            break;
        }
        block     = &blocks[tail];
        next      = nextIndex(tail);
        remaining = block->length;
    }

    float x = startX;
    float y = startY;
    float z = startZ;
    if (plannerBusy()){
        progress += max(step, 0);
        float fraction = progress / block->length;
        x += (block->x - startX) * fraction;
        y += (block->y - startY) * fraction;
        z += (block->z - startZ) * fraction;
    }

    float aChainLength;
    float bChainLength;
    kinematics.inverse(x, y, &aChainLength, &bChainLength);
    if (!leftAxis.attached() || !rightAxis.attached()){attachAxes();}
    leftAxis.write(aChainLength, flowing);
    rightAxis.write(bChainLength, flowing);
    if (sysSettings.zAxisAttached){
        zAxis.write(z);
    }
    sys.xPosition = x;
    sys.yPosition = y;

    SIM_TRACE(x, y, z);
    SIM_MARK(SIM_STEP_END);
    if (!plannerBusy()){SIM_MARK(SIM_IDLE);}
}
