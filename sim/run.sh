#!/usr/bin/env bash
# Runs one firmware ELF through the harness. Usage: run.sh <elf> <setup.gcode> <job.gcode> <out prefix> <wait|buffered> [stop-after-s]
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
nm="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}/bin/avr-nm"
elf="$1"
addr() { "$nm" "$elf" | awk -v s="$1" '$3 == s {print $1}'; }
"$here/harness" "$elf" "$(addr simTrace)" "$(addr __brkval)" "$2" "$3" "$4" "$5" "${6:-0}" "${MAX_SECONDS:-3600}" | tee "$4.txt"
