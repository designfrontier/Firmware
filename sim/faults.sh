#!/usr/bin/env bash
# Line-number fault injection: each fault must run the same lines, once each, as a clean numbered run.
# Usage: faults.sh (after compare.sh has built the firmware and sim/out/job.gcode)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out"
elf="$(dirname "$here")/.pio/build/simprobe/firmware.elf"
echoes() { grep -vE '^[0-9.]+ (<|\[PE|ok|rs N|dwell)' "$1" | sed -n '/ G4 P1$/,$p' | cut -d' ' -f2-; }

"$here/run.sh" "$elf" "$here/setup-triangular.gcode" "$out/job.gcode" "$out/ln-plain" buffered | grep -E 'job time|oks'
echoes "$out/ln-plain.log" > "$out/ln-plain.echo"
NUMBERED=1 "$here/run.sh" "$elf" "$here/setup-numbered.gcode" "$out/job.gcode" "$out/ln-clean" buffered \
  | grep -E 'job time|parse|rs replies|min SP'
echoes "$out/ln-clean.log" | grep -v '^M110' > "$out/ln-clean.echo"
diff -q "$out/ln-plain.echo" "$out/ln-clean.echo" && echo "numbered run echoes the same lines as un-numbered"
tail -1 "$out/ln-clean.trace.csv" | cut -d, -f2-4 > "$out/ln-clean.end"

for fault in drop:500 drop2:800 corrupt:1200 merge:1500 dupok:2000 burst:2500; do
  NUMBERED=1 FAULT=$fault "$here/run.sh" "$elf" "$here/setup-numbered.gcode" "$out/job.gcode" "$out/ln-$fault" buffered \
    > "$out/ln-$fault.summary"
  echoes "$out/ln-$fault.log" | grep -v '^M110' > "$out/ln-$fault.echo"
  same=$(cmp -s "$out/ln-clean.echo" "$out/ln-$fault.echo" && echo "same lines" || echo "LINES DIFFER")
  end=$(tail -1 "$out/ln-$fault.trace.csv" | cut -d, -f2-4)
  echo "== $fault: $same, end $( [ "$end" = "$(cat "$out/ln-clean.end")" ] && echo same || echo "DIFFERS ($end)"), $(grep -E 'rs replies|job time' "$out/ln-$fault.summary" | tr '\n' ' ')"
  python3 "$here/analyze.py" "$out/ln-$fault.trace.csv" "$out/job.gcode" 50 | head -3 | tr '\n' ' '; echo
done
