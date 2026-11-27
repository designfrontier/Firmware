#!/usr/bin/env bash
# Lines a build takes in per second when none of them moves (each G1 repeats the last point), numbered and buffered.
# Usage: intake.sh <elf> <name> (after dense.sh made out/dense/setup.gcode and out/dense/intake.gcode)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out/dense"
NUMBERED=1 "$here/run.sh" "$1" "$out/setup.gcode" "$out/intake.gcode" "$out/intake-$2" buffered > /dev/null
awk '/ ok N[0-9]+$/ {n++; if (n == 10) a = $1; b = $1} END {printf "%s: %.0f lines/s\n", name, (n - 10) / (b - a)}' name="$2" "$out/intake-$2.log"
