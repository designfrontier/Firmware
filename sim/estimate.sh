#!/usr/bin/env bash
# Job time of a whole file on stock 51.292 (one line per ok, 57600) and the planner build (numbered, buffered), on the
# owner's settings from WebControl's webcontrol.json, plus the stock roughing run that has a real timing.
# Usage: estimate.sh <finishing.nc> <roughing.nc> <webcontrol.json> [host gap ms for stock]. Outputs go to sim/out/est.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out/est"
gap="${4:-0}"
mkdir -p "$out"
clean() { sed -e 's/([^)]*)//g' -e 's/;.*//' | tr 'a-z' 'A-Z' | sed 's/[[:space:]]*$//' | grep -v '^$'; }
awk '/^M3/{on=1} on' "$1" | clean > "$out/fin.gcode"
# The real stock timing covers file lines 3-48192; M6 is the tool change pause.
sed -n 3,48192p "$2" | clean | grep -v 'M6$' > "$out/rough.gcode"
settings="$(jq -r '[.[] | arrays | .[] | select(.firmwareKey != null and .firmwareKey < 47 and .value != null and .value != "None")
  | "$\(.firmwareKey)=\(.value)"] | .[]' "$3")"
tail_lines='B08\nG21\nG90\nG0 X0 Y0\nG4 P1\n'
{ echo 'B99 ON'; echo "$settings"; printf "$tail_lines"; } > "$out/setup-stock.gcode"
{ echo 'B99 ON'; echo "$settings"; printf '$47=200\n$48=0.01\n$49=0.8\n'; printf "${tail_lines}M110 N1\n"; } > "$out/setup-planner.gcode"

export MAX_SECONDS=9000
stock="$here/out/base/.pio/build/simprobe/firmware.elf"
planner="$(dirname "$here")/.pio/build/simprobe/firmware.elf"
HOST_GAP_MS="$gap" "$here/run.sh" "$stock" "$out/setup-stock.gcode" "$out/fin.gcode" "$out/fin-stock-$gap" wait > /dev/null &
HOST_GAP_MS="$gap" "$here/run.sh" "$stock" "$out/setup-stock.gcode" "$out/rough.gcode" "$out/rough-stock-$gap" wait > /dev/null &
[ "$gap" = 0 ] && NUMBERED=1 "$here/run.sh" "$planner" "$out/setup-planner.gcode" "$out/fin.gcode" "$out/fin-planner" buffered > /dev/null &
wait
for run in fin-stock-"$gap" rough-stock-"$gap" fin-planner; do
  [ -f "$out/$run.txt" ] || continue
  echo "== $run: $(grep -E 'job time' "$out/$run.txt")"
  python3 "$here/split.py" "$out/$run.trace.csv" "$out/${run%%-*}.gcode"
done
