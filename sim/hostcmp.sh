#!/usr/bin/env bash
# Two builds of the same commit (e.g. macOS and Linux avr-gcc) on the owner's settings, numbered and buffered: compares
# the whole log, trace and chains byte for byte, then the serial output without status reports and the setpoints tick for
# tick, and prints both summaries. Usage: hostcmp.sh <a.elf> <b.elf> <job.gcode>... Outputs go to OUT (default sim/out/hostcmp).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${OUT:-$here/out/hostcmp}"
mkdir -p "$out"
a="$1" b="$2"
shift 2
printf 'B99 ON\n$15=800\n$18=12.6\n$29=1300\n$7=2\n$47=200\n$48=0.01\n$49=0.8\nB08\nG21\nG90\nG0 X0 Y0\nG4 P1\nM110 N1\n' \
  > "$out/setup.gcode"
serial() { cut -d' ' -f2- "$1" | grep -vE '^(<|\[PE:)'; }
same() { cmp -s "$1" "$2" && echo identical || echo DIFFERS; }
for job in "$@"; do
  name="$(basename "$job" .gcode)"
  NUMBERED=1 "$here/run.sh" "$a" "$out/setup.gcode" "$job" "$out/$name-a" buffered > /dev/null &
  NUMBERED=1 "$here/run.sh" "$b" "$out/setup.gcode" "$job" "$out/$name-b" buffered > /dev/null &
  wait
  p="$out/$name"
  echo "== $name: log $(same "$p-a.log" "$p-b.log"), trace $(same "$p-a.trace.csv" "$p-b.trace.csv")," \
    "chains $(same "$p-a.chains.csv" "$p-b.chains.csv"), peaks $(same "$p-a.peaks.csv" "$p-b.peaks.csv")," \
    "serial without status $(cmp -s <(serial "$p-a.log") <(serial "$p-b.log") && echo identical || echo DIFFERS)" \
    "($(serial "$p-b.log" | wc -c | tr -d ' ') bytes)"
  echo "   setpoints: $(python3 "$here/chains.py" "$p-a.chains.csv" "$p-b.chains.csv")"
  diff "$p-a.txt" "$p-b.txt" > /dev/null && echo "   summaries identical:" || echo "   summaries DIFFER (a, then b):"
  grep -vE '^Loaded' "$p-a.txt" | sed 's/^/   a: /'
  diff -q "$p-a.txt" "$p-b.txt" > /dev/null || grep -vE '^Loaded' "$p-b.txt" | sed 's/^/   b: /'
done
