#!/usr/bin/env bash
# Two builds on the same jobs, numbered and buffered at $47=200 $49=0.8: serial output without the status reports must
# match byte for byte, and at $15=200, where neither build starves the planner, so must every tick's setpoints.
# Usage: identical.sh <old.elf> <new.elf> <job.gcode>... (after dense.sh made out/dense/setup.gcode)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out/identical"
mkdir -p "$out"
old="$1" new="$2"
shift 2
(grep -v '^G4\|^M110' "$here/out/dense/setup.gcode"; printf '$15=200\nG4 P1\nM110 N1\n') > "$out/setup-slow.gcode"
serial() { cut -d' ' -f2- "$1" | grep -vE '^(<|\[PE:)'; }
for job in "$@"; do
  name="$(basename "$job" .gcode)"
  for build in old new; do
    elf="$old"; [ "$build" = new ] && elf="$new"
    NUMBERED=1 "$here/run.sh" "$elf" "$here/out/dense/setup.gcode" "$job" "$out/$name-$build" buffered > /dev/null &
    NUMBERED=1 "$here/run.sh" "$elf" "$out/setup-slow.gcode" "$job" "$out/$name-slow-$build" buffered > /dev/null &
  done
  wait
  for speed in "" -slow; do
    cmp -s <(serial "$out/$name$speed-old.log") <(serial "$out/$name$speed-new.log") && same="identical" || same="DIFFERS"
    echo "== $name$speed: serial $same ($(serial "$out/$name$speed-new.log" | wc -c | tr -d ' ') bytes), job time" \
      "$(grep -h 'job time' "$out/$name$speed-old.txt" "$out/$name$speed-new.txt" | cut -d' ' -f3 | tr '\n' ' ')"
    echo "   $(python3 "$here/chains.py" --from-move "$out/$name$speed-old.chains.csv" "$out/$name$speed-new.chains.csv")"
  done
done
