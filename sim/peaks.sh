#!/usr/bin/env bash
# [PE:] peak fields: motion against 0f927ec at $49=0 and 0.8, the peaks against the per-tick chains.csv, and the
# overshoot the simlag build's slow motor gives. Usage: peaks.sh (after feedforward.sh made out/ff-aircut.gcode and out/ff-job.gcode)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
out="$here/out"
pio="${PIO:-pio}"

# 0f927ec printing four zero peaks, so its serial output matches; the longer tick still slows boot, so the job
# starts a few ticks later here and runs are compared from their first move
[ -d "$out/ff0f9" ] || git -C "$root" worktree add -q --detach "$out/ff0f9" 0f927ec
(cd "$out/ff0f9" && git checkout -q . && sed -i.orig 's|^        Serial.print(queued);$|&\n        Serial.print(F(",0.00,0.00,0.00,0.00"));|' cnc_ctrl_v1/Report.cpp && rm cnc_ctrl_v1/Report.cpp.orig)
(cd "$out/ff0f9" && "$pio" run -s -e simprobe)
(cd "$root" && "$pio" run -s -e simprobe && "$pio" run -s -e simlag)

for gain in 0 0.8 1.5; do
  (grep -v '^G4' "$here/setup-triangular.gcode"; [ "$gain" = 0 ] || echo "\$49=$gain"; echo "G4 P1") > "$out/setup-pk$gain.gcode"
done
run() { "$here/run.sh" "$1" "$out/setup-pk$2.gcode" "$out/ff-$3.gcode" "$out/pk-$3-$2-$4" buffered > /dev/null; }
for work in aircut job; do
  for gain in 0 0.8; do
    run "$out/ff0f9/.pio/build/simprobe/firmware.elf" $gain $work old &
    run "$root/.pio/build/simprobe/firmware.elf" $gain $work new &
  done
done
for gain in 0 0.8 1.5; do run "$root/.pio/build/simlag/firmware.elf" $gain aircut lag & done
wait

for work in aircut job; do
  for gain in 0 0.8; do
    echo "== $work, \$49=$gain: $(grep -E 'job time|isr \(' "$out/pk-$work-$gain-new.txt" | tr '\n' ' ')"
    echo "0f927ec: $(grep -E 'isr \(' "$out/pk-$work-$gain-old.txt"); motion $(python3 "$here/chains.py" --from-move "$out/pk-$work-$gain-old.chains.csv" "$out/pk-$work-$gain-new.chains.csv")"
    python3 "$here/peaks.py" "$out/pk-$work-$gain-new"
  done
done
for gain in 0 0.8 1.5; do
  echo "== slow motor (simlag), aircut, \$49=$gain"
  python3 "$here/peaks.py" "$out/pk-aircut-$gain-lag"
  python3 "$here/chains.py" "$out/pk-aircut-$gain-lag.chains.csv" | grep stops
done
