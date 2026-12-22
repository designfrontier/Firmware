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

// Look-ahead motion planner: queued XYZ lines with acceleration-limited speed profiles

#ifndef planner_h
#define planner_h

#define PLANNER_BLOCKS      16     // ring size; holds PLANNER_BLOCKS - 1 queued lines
#define DEFAULT_ACCELERATION        50.0   // mm/s^2 along the path, $47
#define DEFAULT_JUNCTION_DEVIATION  0.01   // mm, grbl's cornering tolerance, $48
#define MAX_FEED_FORWARD    1.5    // $49, the fraction of the chain speed fed to the motors
#define ARC_TOLERANCE       0.01   // mm, chord error of arc segments

void  plannerReset();
bool  plannerBusy();
bool  plannerHeld();
void  plannerDrain();
void  plannerPosition(float*, float*, float*);
void  plannerLine(const float&, const float&, const float&, float);
void  plannerTick();
void  plannerReport(long*, byte*);

#endif
