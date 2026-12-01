#include <Servo.h>

/*This file is pa
    Maslow Control Software is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.
    You should have received a copy of the GNU General Public License
    along with the Maslow Control Software.  If not, see <http://www.gnu.org/licenses/>.

    Copyright 2014-2023 Bar Smith*/


/* To the projects contributers:
 *
 * it is highly recommended to activate warning output of the arduino gcc compiler.
 * Compiler warnings are a great help to keep the codebase clean and can give clues
 * to potentally wrong code. Also, if a codebase produces too many warnings it gets
 * more likely that possibly important warnings could be overlooked.
 *
 * Since the Arduino IDE suppresses any compiler output by default we have to activate it.
 *
 * Therefore Arduino IDE users need to activate compiler output in the
 * preferences dialog. Additionally Arduino IDE needs to tell the compiler to generate
 * warning  messages. This is done in the Arduino IDE's preferences.txt file - you can
 * get there via the Preferences Dialog - there is a link to the file at the bottom.
 * Edit the line "compiler.warning_level=none" to "compiler.warning_level=all"
 * and restart the IDE.
 */
// Holey 51.291

// LM298 version 1.0, 1.1, 1.2
// TLE5206 version 1.3, 1.4
// TB6643 version 1.5b (easbay)
// TLE9201 version 1.6
// TB6643 version 1.8 (independent)
// 1.9 is polulu board not completed
// 1.10 an independent TB6643 alpha board
// Frankenshield 1.11 (this was TLE9201 for L and R with a separate LM298 as z axis
// 1.12 is is an LM 298 triple board conglomerate.  Same chips as 1.2, but no shared chips or boards.  A separate 2 channel board per channel.

#include "Maslow.h"
#include <EEPROM.h>

// Define system global state structure
system_t sys;

// Define the global settings storage - treat as readonly
settings_t sysSettings;

// Global realtime executor bitflag variable for setting various alarms.
byte systemRtExecAlarm;

// Define global flag for FAKE_SERVO state
int FAKE_SERVO_STATE = 0;

// Define axes, it might be tighter to define these within the sys struct
Axis leftAxis;
Axis rightAxis;
Axis zAxis;

// Define kinematics, is it necessary for this to be a class?  Is this really
// going to be reused?
Kinematics kinematics;

#ifdef SIM_PROBE
volatile simTrace_t simTrace;
#endif

void setup(){
    Serial.begin(115200);
    Serial.print(F("PCB v1."));
    Serial.print(getPCBVersion());
    if (TLE5206 == true) { Serial.print(F(" TLE5206 ")); }
    if (TLE9201 == true) { Serial.print(F(" TLE9201 ")); }
    if (TB6643 == true)  { Serial.print(F(" TB6643 ")); }
    if (Franken9201 == true) {Serial.print(F(" Franken 9201 with LM298 Z")); }
    Serial.println(F(" Detected"));
    sys.inchesToMMConversion = 1;
    sys.writeStepsToEEPROM = false;
    FAKE_SERVO_STATE = EEPROM[ FAKE_SERVO ];
    if (FAKE_SERVO_STATE == FAKE_SERVO_PERMITTED) { // only this value is accepted
        Serial.println(F("FAKE_SERVO on"));         // to turn this on
    } else {
        Serial.println(F("FAKE_SERVO off"));        // otherwise 
        EEPROM[ FAKE_SERVO ] = 0;                   // force it to the 'off' value
    }
    settingsLoadFromEEprom();
    // if (sys.feedrate == 0){
    //    sys.feedrate = sysSettings.maxFeed * 3 / 4;  // removed 4/10/21
    // }
    setupAxes();
    settingsLoadStepsFromEEprom();
    // Set initial desired position of the machine to its current position
    leftAxis.write(leftAxis.read());
    rightAxis.write(rightAxis.read());
    zAxis.write(zAxis.read());
    readyCommandString.reserve(INCBUFFERLENGTH);           //Allocate memory so that this string doesn't fragment the heap as it grows and shrinks
    gcodeLine.reserve(INCBUFFERLENGTH);

    #ifndef SIMAVR // Using the timer will crash simavr, so we disable it.
                   // Instead, we'll run runsOnATimer periodically in loop().
    Timer1.initialize(LOOPINTERVAL);
    Timer1.attachInterrupt(runsOnATimer);
    #endif

    Serial.println(F("Grbl v1.00"));  // Why GRBL?  Apparently because some programs are silly and look for this as an initialization command
    Serial.println(F("ready"));
    reportStatusMessage(STATUS_OK);

}

void runsOnATimer(){
    static volatile bool inTick = false;
    if (inTick){
        SIM_MARK(SIM_TICK_OVERRUN);
        return;
    }
    inTick = true;
    SIM_MARK(SIM_ISR_START);

    // The tick takes milliseconds: let the encoder and serial interrupts in (Encoder::read() did anyway)
    byte sreg = SREG;
    sei();
    #if misloopDebug > 0
    if (inMovementLoop && !movementUpdated){
        movementFail = true;
    }
    #endif
    movementUpdated = false;
    leftAxis.computePID();
    rightAxis.computePID();
    leftAxis.trackPeaks();
    rightAxis.trackPeaks();
    SIM_CHAINS();
    zAxis.computePID();
    plannerTick();
    SREG = sreg;
    SIM_MARK(SIM_ISR_END);
    inTick = false;
}

void loop(){
    // This section is called on startup and whenever a stop command is issued
    initGCode();
    if (sys.stop){               // only called on sys.stop to prevent stopping
        initMotion();            // on USB disconnect.  Might consider removing
        bit_false(sys.pause, PAUSE_FLAG_FEED_HOLD);
        setSpindlePower(false);  // this restriction for safety if we are
        laserOff();
    }                            // comfortable that USB disconnects are
                                 // not a common occurrence anymore
    kinematics.init();

    // Let's go!
    sys.stop = false;            // We should consider an abort option which
                                 // is not reset automatically such as a software
                                 // limit
    while (!sys.stop){
        gcodeExecuteLoop();
        #ifdef SIMAVR // Normally, runsOnATimer() will, well, run on a timer. See also setup().
        runsOnATimer();
        #endif
        execSystemRealtime();
    }
}
