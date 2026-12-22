#!/usr/bin/env bash
# Feed hold (0x0B) and ~ at the owner's settings: stop distance and time, path, every line once, ! during a hold,
# a $47 change pending, a hold while idle, and one long enough for the motors to release ($9). Usage: hold.sh (after dense.sh made out/dense/s1.gcode)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out/hold"
elf="$(dirname "$here")/.pio/build/simprobe/firmware.elf"
mkdir -p "$out"
cp "$here/hold.gcode" "$here/out/dense/s1.gcode" "$out/"
(head -3 "$here/hold.gcode"; echo '$47=100'; tail -n +4 "$here/hold.gcode") > "$out/accel.gcode"
printf 'G21\nG90\nG4 P500\nG1 X10 F800\n' > "$out/idle.gcode"
echoes() { grep -vE '^[0-9.]+ (<|\[PE|ok|rs N|dwell|>>>)' "$1" | sed -n '/ G4 P1$/,$p' | cut -d' ' -f2- | grep -v '^M110'; }
run() { NUMBERED=1 "$here/run.sh" "$elf" "$here/setup-hold.gcode" "$out/$1.gcode" "$out/$2" buffered "${3:-0}" > /dev/null; }

run hold ref & run s1 s1-ref & run accel accel-ref & run idle idle-ref &
HOLD_AT=5 RESUME_AFTER=0.5 run hold line &
HOLD_AT=17.0037 RESUME_AFTER=0.5 run hold arc &
HOLD_AT=25.0071 RESUME_AFTER=0.5 run hold z &
HOLD_AT=3.0013 RESUME_AFTER=0.5 run s1 dense &
HOLD_AT=5 RESUME_AFTER=3 run hold release &
wait
HOLD_AT=5 run hold stop 5.3 & HOLD_AT=5 run hold slowing 5.02 &
HOLD_AT=5 RESUME_AFTER=0.5 run accel accel &
HOLD_AT=0.1 RESUME_AFTER=1 run idle idle &
wait

for case in line:hold:ref release:hold:ref arc:hold:ref z:hold:ref dense:s1:s1-ref accel:accel:accel-ref idle:idle:idle-ref; do
  IFS=: read -r name job ref <<< "$case"
  same=$(cmp -s <(echoes "$out/$name.log") <(echoes "$out/$ref.log") && echo "every line once, as without the hold" || echo "LINES DIFFER")
  echo "== $name: $same; $(grep -E 'alarms|job time' "$out/$name.txt" | sed 's/.*oks/oks/' | tr '\n' ' ')"
  python3 "$here/hold.py" "$out/$name" "$out/$ref" "$out/$job.gcode" 200
  python3 "$here/analyze.py" "$out/$name.trace.csv" "$out/$job.gcode" 200 | sed -n 3p
done
for name in stop slowing; do
  echo "== ! $( [ $name = stop ] && echo 'while held' || echo 'while slowing'): $(grep -E '^after !' "$out/$name.txt")"
  echo "   then $(grep -A30 '>>> !' "$out/$name.log" | grep -m1 '<' | cut -d' ' -f2 | cut -c1-24)"
done
echo "== \$47=100 waits for the held moves: ~ at $(grep -m1 ">>> ~" "$out/accel.log" | cut -d" " -f1) s, \$47=100 stored at $(grep -m1 "value received: 100" "$out/accel.log" | cut -d" " -f1) s"
echo "== idle: $(grep -A20 '>>> hold' "$out/idle.log" | grep -m1 '<' | cut -d' ' -f2 | cut -c1-24)"
