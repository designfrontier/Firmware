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

// Timing probes for the simavr harness in sim/; empty unless built with -DSIM_PROBE

#ifndef sim_h
#define sim_h

#define SIM_ISR_START     1
#define SIM_ISR_END       2
#define SIM_STEP_START    3
#define SIM_STEP_END      4
#define SIM_LINE_START    5
#define SIM_LINE_END      6
#define SIM_MOVE_START    7
#define SIM_MOVE_END      8
#define SIM_TICK_OVERRUN  9
#define SIM_IDLE          10
#define SIM_PLAN_START    11
#define SIM_PLAN_END      12
#define SIM_PEAKS         13

#ifdef SIM_PROBE
struct simTrace_t { float x, y, z, chains[8]; };
extern volatile simTrace_t simTrace;
#define SIM_MARK(v) (GPIOR0 = (v))
#define SIM_TRACE(a, b, c) do { simTrace.x = (a); simTrace.y = (b); simTrace.z = (c); } while (0)
// Left and right: setpoint and encoder (mm), and the RPM request; then whether each is attached
#define SIM_CHAINS() do { volatile float* c = simTrace.chains; c[0] = leftAxis.setpoint(); c[1] = leftAxis.read(); \
    c[2] = leftAxis.pidOutput(); c[3] = rightAxis.setpoint(); c[4] = rightAxis.read(); c[5] = rightAxis.pidOutput(); \
    c[6] = leftAxis.attached(); c[7] = rightAxis.attached(); } while (0)
#else
#define SIM_MARK(v)
#define SIM_TRACE(a, b, c)
#define SIM_CHAINS()
#endif

#endif
