#!/usr/bin/env bash
# The owner's run.nc dense stretches (0.15-0.2 mm segments at F1000), numbered and buffered, at $47=200 $49=0.8.
# Usage: dense.sh <run.nc> <elf> <name>. Outputs go to sim/out/dense.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out/dense"
mkdir -p "$out"
clean() { sed -e 's/([^)]*)//g' -e 's/;.*//' | tr 'a-z' 'A-Z' | sed 's/[[:space:]]*$//' | grep -v '^$'; }
slice() {
  local last; last="$(head -n "$(($1 - 1))" "$run" | clean)"
  word() { echo "$last" | grep -oE "$1-?[0-9.]+" | tail -1; }
  printf 'G21\nG90\nG0 %s %s %s\nG1 %s\n' "$(word X)" "$(word Y)" "$(word Z)" "$(word F)"
  sed -n "$1,$2p" "$run" | clean
}
run="$1"
[ -f "$out/s1.gcode" ] || slice 6800 7800 > "$out/s1.gcode"
[ -f "$out/s2.gcode" ] || slice 10200 10900 > "$out/s2.gcode"
(grep -v '^G4\|^M110' "$here/setup-numbered.gcode"; printf '$47=200\n$49=0.8\nG4 P1\nM110 N1\n') > "$out/setup.gcode"
for s in s1 s2; do
  NUMBERED=1 "$here/run.sh" "$2" "$out/setup.gcode" "$out/$s.gcode" "$out/$3-$s" buffered > /dev/null
  echo "== $3 $s: $(grep -E 'job time|parse to move|non-move' "$out/$3-$s.txt" | tr '\n' ' ')"
  python3 "$here/dense.py" "$out/$3-$s"
done
