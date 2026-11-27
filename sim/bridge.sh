#!/usr/bin/env bash
# Serves a firmware ELF's UART0 on a pty in real time, for a host such as WebControl to open as its serial port.
# Usage: bridge.sh <elf> <out prefix>. The pty's name goes to <prefix>.pty; the log, with host lines as "> ", to
# <prefix>.log; the setpoint trace to <prefix>.trace.csv. Write faults to the FIFO <prefix>.ctl, one per line:
# drop (the next numbered or G host line), corrupt (the next numbered one), dropok (the next "ok N"), droprs (the next numbered line and its
# resend), reset, trace <path> (start a new trace file). Opening the pty resets the Mega, as DTR does (NORESET=1 not), and its bootloader holds it for a second.
# A host whose baud (pty-baud.dylib puts it in the pty termios) is not the firmware's sends and gets garbage, and
# dropping DTR resets the Mega.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
nm="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}/bin/avr-nm"
addr() { "$nm" "$1" | awk -v s="$2" '$3 == s {print $1}'; }
BRIDGE=1 exec "$here/harness" "$1" "$(addr "$1" simTrace)" "$(addr "$1" __brkval)" /dev/null /dev/null "$2"
