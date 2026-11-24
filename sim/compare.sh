#!/usr/bin/env bash
# Baseline (stock motion, the probes commit) vs planner on a slice of a real job, both kinematics.
# Usage: compare.sh <workload.nc> [lines]. Needs PlatformIO (PIO=path/to/pio) and ./build-harness.sh run once.
# Outputs (logs, traces, summaries) go to sim/out.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
out="$here/out"
pio="${PIO:-pio}"
lines="${2:-3000}"
mkdir -p "$out"

# The job from its first M3 on (skipping the tool-change pause), cleaned as WebControl sends it.
awk '/^M3/{on=1} on' "$1" | sed -e 's/([^)]*)//g' -e 's/;.*//' | tr 'a-z' 'A-Z' | sed 's/[[:space:]]*$//' \
  | grep -v '^$' > "$out/job-all.gcode"
head -n "$lines" "$out/job-all.gcode" > "$out/job.gcode"

base="$(git -C "$root" log --format=%H -1 --grep='Add simavr timing probes')"
[ -d "$out/base" ] || git -C "$root" worktree add -q --detach "$out/base" "$base"
(cd "$out/base" && "$pio" run -s -e simprobe)
(cd "$root" && "$pio" run -s -e simprobe)
size="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}/bin/avr-size"
"$size" -A "$out/base/.pio/build/simprobe/firmware.elf" "$root/.pio/build/simprobe/firmware.elf" | grep -E '^(.data|.bss) |firmware'

for kin in triangular quadrilateral; do
  for run in "base wait $out/base" "planner buffered $root" "planner wait $root"; do
    set -- $run
    echo "== $kin $1 ($2 streaming)"
    "$here/run.sh" "$3/.pio/build/simprobe/firmware.elf" "$here/setup-$kin.gcode" "$out/job.gcode" "$out/$kin-$1-$2" "$2" \
      | grep -v '^Loaded'
    python3 "$here/analyze.py" "$out/$kin-$1-$2.trace.csv" "$out/job.gcode" 100 800 "$([ "$1" = base ] && echo raw || true)"
  done
done

echo "== planner on test.gcode (corners, a reversal, arcs, G4, M5, Z moves, G91)"
"$here/run.sh" "$root/.pio/build/simprobe/firmware.elf" "$here/setup-triangular.gcode" "$here/test.gcode" "$out/test" buffered \
  | grep -E 'job time|overruns'
python3 "$here/analyze.py" "$out/test.trace.csv" "$here/test.gcode"
echo "== ! one second into test.gcode"
"$here/run.sh" "$root/.pio/build/simprobe/firmware.elf" "$here/setup-triangular.gcode" "$here/test.gcode" "$out/stop" buffered 1 \
  | grep -E 'after !'

# A host that waits gap ms after each ok before sending the next line (USB and host latency, or v0.94's pacing).
for gap in 10 50; do
  for run in "base $out/base" "planner $root"; do
    set -- $run
    echo "== triangular $1, one line per ok, ${gap} ms gap: $(HOST_GAP_MS=$gap "$here/run.sh" "$2/.pio/build/simprobe/firmware.elf" \
      "$here/setup-triangular.gcode" "$out/job.gcode" "$out/gap$gap-$1" wait | grep 'job time')"
  done
done
