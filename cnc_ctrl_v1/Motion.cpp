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

// This contains all of the Motion commands

#include "Maslow.h"

// Flag for when to send movement commands
volatile bool  movementUpdated  =  false;
// Global variables for misloop tracking
#if misloopDebug > 0
  volatile bool  inMovementLoop   =  false;
  volatile bool  movementFail     =  false;
#endif

void initMotion(){
    // Called on startup or after a stop command
    plannerReset();
    leftAxis.stop();
    rightAxis.stop();
    if(sysSettings.zAxisAttached){
      zAxis.stop();
    }
}


float calculateFeedrate(const float& stepSizeMM, const float& usPerStep){
    /*
    Calculate the time delay between each step for a given feedrate
    */
    
    #define MINUTEINUS 60000000.0
    
    // derivation: ms / step = 1 min in ms / dist in one min
    
    float tempFeedrate = (stepSizeMM*MINUTEINUS)/usPerStep;
    
    return tempFeedrate;
}

float computeStepSize(const float& MMPerMin){
    /*
    
    Determines the minimum step size which can be taken for the given feed-rate
    based on the loop interval frequency.  Converts to MM per microsecond first,
    then mutiplies by the number of microseconds in each loop interval
    
    */
    return LOOPINTERVAL*(MMPerMin/(60 * 1000000));
}
 
void movementUpdate(){
  #if misloopDebug > 0
  if (movementFail){
    Serial.println("Movement loop failed to complete before interrupt.");
    movementFail = false;
  }
  #endif
  movementUpdated = true;
}


void  singleAxisMove(Axis* axis, const float& endPos, const float& MMPerMin){
    /*
    Takes a pointer to an axis object and moves that axis to endPos at speed MMPerMin
    */
    
    float startingPos          = axis->read();
    float moveDist             = endPos - startingPos; //total distance to move
    
    float direction            = moveDist/abs(moveDist); //determine the direction of the move
    
    float stepSizeMM           = computeStepSize(MMPerMin);                    //step size in mm

    //the argument to abs should only be a variable -- splitting calc into 2 lines
    long finalNumberOfSteps    = abs(moveDist/stepSizeMM);      //number of steps taken in move
    finalNumberOfSteps = abs(finalNumberOfSteps);
    stepSizeMM = stepSizeMM*direction;
    
    long numberOfStepsTaken    = 0;
    
    //attach the axis we want to move
    axis->attach();
    
    float whereAxisShouldBeAtThisStep = startingPos;
    #if misloopDebug > 0
    inMovementLoop = true;
    #endif
    while(numberOfStepsTaken < finalNumberOfSteps){
        if (!movementUpdated) {
          //find the target point for this step
          whereAxisShouldBeAtThisStep += stepSizeMM;
          
          //write to axis
          axis->write(whereAxisShouldBeAtThisStep);
          movementUpdate();
          
          // Run realtime commands
          execSystemRealtime();
          if (sys.stop){return;}
          
          //increment the number of steps taken
          numberOfStepsTaken++;
        }
    }
    #if misloopDebug > 0
    inMovementLoop = false;
    #endif
    
    axis->endMove(endPos);
    
}

// return the sign of the parameter
int sign(double x) { return x<0 ? -1 : 1; }

// why does this return anything
int   arc(const float& X1, const float& Y1, const float& Z1, const float& X2, const float& Y2, const float& Z2, const float& centerX, const float& centerY, const float& MMPerMin, const float& direction){
    /*
    
    Move the machine through an arc from point (X1, Y1) to point (X2, Y2) along the 
    arc defined by center (centerX, centerY) at speed MMPerMin
    
    */
    
    // Compute geometry.
    float pi                     =  3.1415;
    float radius                 =  sqrt( sq(centerX - X1) + sq(centerY - Y1) ); 
    float circumference          =  2.0*pi*radius;
    
    float startingAngle          =  atan2(Y1 - centerY, X1 - centerX);
    float endingAngle            =  atan2(Y2 - centerY, X2 - centerX);
    
    // Compute chord height of arc.
    float chordSquared           = sqrt(sq(X2 - X1) + sq(Y2 - Y1));
    float tau                    = sqrt( sq(radius) - (chordSquared/4.0));
    float chordHeight            = radius - tau;

    // Determine if Z axis will be used.
    bool useZ = true;
    if (isnan(Z1) || isnan(Z2) || !sysSettings.zAxisAttached) {
      useZ = false;
    }

    // Compute angle between lines.
    float theta                  =  endingAngle - startingAngle;
    if (direction == COUNTERCLOCKWISE){
        if (theta <= 0){
            theta += 2*pi;
        }
    }
    else {
        //CLOCKWISE
        if (theta >= 0){
            theta -= 2*pi;
        }
    }
    if ((sign(theta) != sign(direction)) || ((abs(chordHeight) < .01) && (abs(theta) < 0.5)) || (radius > 25400)) {
      // There is a parameter error in this line of gcode, either in the size of the angle calculated
      //  or the chord height of the arc between the starting and ending points
      // In either case, the gcode cut was essentially a straight line, so 
      // Replace it with a G1 cut to the endpoint
      String gcodeSubstitution = "G1 X";
      gcodeSubstitution += String(X2 / sys.inchesToMMConversion, 3) + " Y" + String(Y2 / sys.inchesToMMConversion, 3);
      if (useZ) {
        gcodeSubstitution += " Z" + String(Z2 / sys.inchesToMMConversion, 3) + " ";
      }
      Serial.println("Large-radius arc replaced by straight line to improve accuracy: " + gcodeSubstitution);
      G1(gcodeSubstitution, 1);
      return 1;
    }

    SIM_MARK(SIM_MOVE_START);
    float arcLengthMM  = fabs(circumference * (theta / (2*pi) ));
    float segmentMM    = (radius > ARC_TOLERANCE) ? 2*sqrt(ARC_TOLERANCE*(2*radius - ARC_TOLERANCE)) : arcLengthMM;
    long  segments     = max(1L, long(ceil(arcLengthMM / segmentMM)));
    float feedMMPerMin = constrain(MMPerMin, 1, sysSettings.maxFeed);

    float plannedX, plannedY, plannedZ;
    plannerPosition(&plannedX, &plannedY, &plannedZ);
    float zStart = useZ ? Z1 : plannedZ;
    float zEnd   = useZ ? Z2 : plannedZ;

    for (long i = 1; i < segments; i++){
        float fraction = float(i)/float(segments);
        float angle    = startingAngle + theta*fraction;
        plannerLine(radius * cos(angle) + centerX, radius * sin(angle) + centerY, zStart + (zEnd - zStart)*fraction, feedMMPerMin);
        if (sys.stop){
            SIM_MARK(SIM_MOVE_END);
            return 1;
        }
    }
    plannerLine(X2, Y2, zEnd, feedMMPerMin);
    SIM_MARK(SIM_MOVE_END);

    return 1;
}

void  motionDetachIfIdle(){
    /*
    
    This function is called every time the main loop runs. When the machine is executing a move it is not called, but when the machine is
    not executing a line it is called regularly and causes the motors to hold their positions.
    
    */
    
    if (plannerBusy() && !plannerHeld()){return;}
    leftAxis.detachIfIdle();
    rightAxis.detachIfIdle();
    zAxis.detachIfIdle();
}
