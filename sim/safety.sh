#!/usr/bin/env bash
# Safety checks on the current build (after compare.sh): alarm, ! mid-queue, power cycle mid-queue,
# un-numbered one-line-per-ok streaming, and $47 changed between jobs.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out"
elf="$(dirname "$here")/.pio/build/simprobe/firmware.elf"
run() { "$here/run.sh" "$elf" "$@" | grep -v '^Loaded'; }

echo "== sled not keeping up (no FAKE_SERVO, so the encoders never move)"
printf '$15=800\nB08\nG4 P1\n' > "$out/setup-alarm.gcode"
MAX_SECONDS=30 run "$out/setup-alarm.gcode" "$here/test.gcode" "$out/safe-alarm" buffered > /dev/null
grep -m1 ALARM "$out/safe-alarm.log" | cut -c1-60
grep -A6 -m1 ALARM "$out/safe-alarm.log" | grep -E 'Forward|position loaded' | head -2

echo "== ! with the queue full (numbered)"
NUMBERED=1 run "$here/setup-numbered.gcode" "$out/job.gcode" "$out/safe-stop" buffered 20 | grep -E 'after !|job time'
grep -A12 '>>> !' "$out/safe-stop.log" | grep -E '^[0-9.]+ (ok|\[PE)' | head -2

echo "== power cycle with the queue full (numbered)"
NUMBERED=1 RESET_AT=20 run "$here/setup-numbered.gcode" "$out/job.gcode" "$out/safe-reset" buffered | grep -E 'after power'
grep -A40 'power cycle' "$out/safe-reset.log" | grep -E 'PCB|ready|\[PE' | head -3

echo "== un-numbered, one line per ok (stock-mode WebControl)"
run "$here/setup-triangular.gcode" "$out/job.gcode" "$out/safe-plain" wait | grep -E 'job time|oks|overruns'
python3 "$here/analyze.py" "$out/safe-plain.trace.csv" "$out/job.gcode" 50

echo "== \$47=25 between two runs of test.gcode (first at the default 50)"
(cat "$here/test.gcode"; echo '$47=25'; cat "$here/test.gcode") > "$out/two-jobs.gcode"
run "$here/setup-triangular.gcode" "$out/two-jobs.gcode" "$out/safe-accel" buffered | grep -E 'job time|errors'
at=$(grep -m1 'value received: 25' "$out/safe-accel.log" | cut -d' ' -f1)
python3 "$here/analyze.py" "$out/safe-accel.trace.csv" "$out/two-jobs.gcode" 50 | sed -n 3p
ANALYZE_FROM=$at python3 "$here/analyze.py" "$out/safe-accel.trace.csv" "$out/two-jobs.gcode" 25 | sed -n 3p

echo "== boot on settings a stock 51.292 wrote (EEPROM carried over, as a flash does)"
base="$out/base/.pio/build/simprobe/firmware.elf"
printf 'B99 ON\n$15=800\n$7=2\n$46=100\nG4 P1\n' > "$out/setup-stock.gcode"
echo 'G4 P1' > "$out/empty-job.gcode"
SETUP_EXTRA= EEPROM_OUT="$out/stock.eeprom" "$here/run.sh" "$base" "$out/setup-stock.gcode" "$out/empty-job.gcode" "$out/safe-stock" wait > /dev/null
printf '$$\n' > "$out/dump.gcode"
SETUP_EXTRA= EEPROM_IN="$out/stock.eeprom" run "$out/empty-job.gcode" "$out/dump.gcode" "$out/safe-upgrade" wait > /dev/null
{ grep -cE 'EEPROM read fail' "$out/safe-upgrade.log" || true; } | sed 's/^/EEPROM read fail lines: /'
grep -E '\$(7|15|46|47|48|49)=' "$out/safe-upgrade.log" | cut -d' ' -f2
