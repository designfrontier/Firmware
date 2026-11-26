#!/usr/bin/env bash
# Runs one firmware ELF through the harness. Usage: run.sh <elf> <setup.gcode> <job.gcode> <out prefix> <wait|buffered> [stop-after-s]
# SETUP_EXTRA=<line> runs that line just before the setup's G4 P1 (e.g. SETUP_EXTRA='$49=1' for safety.sh, faults.sh).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
nm="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}/bin/avr-nm"
elf="$1"
setup="$2"
if [ -n "${SETUP_EXTRA:-}" ]; then
  setup="$4.setup.gcode"
  awk -v extra="$SETUP_EXTRA" '/^G4 P1$/ && !done {print extra; done=1} {print}' "$2" > "$setup"
fi
addr() { "$nm" "$elf" | awk -v s="$1" '$3 == s {print $1}'; }
"$here/harness" "$elf" "$(addr simTrace)" "$(addr __brkval)" "$setup" "$3" "$4" "$5" "${6:-0}" "${MAX_SECONDS:-3600}" | tee "$4.txt"
