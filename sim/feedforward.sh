#!/usr/bin/env bash
# $49 feed-forward gains against c77bd97 (no feed-forward), on an air cut and a 3000-line job slice.
# Usage: feedforward.sh <aircut.nc> <job.nc>. Needs PlatformIO (PIO=path/to/pio) and ./build-harness.sh run once.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
out="$here/out"
pio="${PIO:-pio}"
clean() { sed -e 's/([^)]*)//g' -e 's/;.*//' | tr 'a-z' 'A-Z' | sed 's/[[:space:]]*$//' | grep -v '^$'; }
clean < "$1" > "$out/ff-aircut.gcode"
awk '/^M3/{on=1} on' "$2" | clean > "$out/ff-job-all.gcode"
head -n 3000 "$out/ff-job-all.gcode" > "$out/ff-job.gcode"

# c77bd97 with this branch's chain probe
[ -d "$out/c77" ] || git -C "$root" worktree add -q --detach "$out/c77" c77bd97
git -C "$root" diff c77bd97 -- cnc_ctrl_v1/Sim.h cnc_ctrl_v1/cnc_ctrl_v1.ino | (cd "$out/c77" && git checkout -q . && git apply)
(cd "$out/c77" && "$pio" run -s -e simprobe)
(cd "$root" && "$pio" run -s -e simprobe)

for work in aircut job; do
  for gain in c77 0 0.5 0.8 1.0 1.2; do
    elf="$root/.pio/build/simprobe/firmware.elf"
    [ "$gain" = c77 ] && elf="$out/c77/.pio/build/simprobe/firmware.elf"
    (grep -v '^G4' "$here/setup-triangular.gcode"; case $gain in c77|0) ;; *) echo "\$49=$gain";; esac; echo "G4 P1") > "$out/setup-ff$gain.gcode"
    "$here/run.sh" "$elf" "$out/setup-ff$gain.gcode" "$out/ff-$work.gcode" "$out/ff-$work-$gain" buffered > /dev/null &
  done
  wait
  for gain in c77 0 0.5 0.8 1.0 1.2; do
    echo "== $work, \$49=$gain: $(grep -E 'errors|job time|isr \(' "$out/ff-$work-$gain.txt" | tr '\n' ' ')"
    python3 "$here/analyze.py" "$out/ff-$work-$gain.trace.csv" "$out/ff-$work.gcode" 50 | sed -n '1,3p'
    python3 "$here/chains.py" "$out/ff-$work-$gain.chains.csv"
  done
  echo "== $work, \$49=0 (the default) against c77bd97: $(python3 "$here/chains.py" "$out/ff-$work-c77.chains.csv" "$out/ff-$work-0.chains.csv")"
done
