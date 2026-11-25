#!/usr/bin/env bash
# Planner job time and tick CPU against $47 acceleration and $48 junction deviation (after compare.sh).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out"
elf="$(dirname "$here")/.pio/build/simprobe/firmware.elf"
for pair in "100 0.05" "50 0.05" "25 0.05" "50 0.01" "25 0.01"; do
  set -- $pair
  (grep -v '^G4' "$here/setup-triangular.gcode"; echo "\$47=$1"; echo "\$48=$2"; echo "G4 P1") > "$out/setup-a$1-j$2.gcode"
  "$here/run.sh" "$elf" "$out/setup-a$1-j$2.gcode" "$out/job.gcode" "$out/sweep-a$1-j$2" buffered > /dev/null
  echo "== \$47=$1 \$48=$2: $(grep -E 'job time|isr \(' "$out/sweep-a$1-j$2.txt" | tr '\n' ' ')"
  python3 "$here/analyze.py" "$out/sweep-a$1-j$2.trace.csv" "$out/job.gcode" "$1" | sed -n 2,3p | tr '\n' ' '; echo
done
