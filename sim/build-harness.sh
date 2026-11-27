#!/usr/bin/env bash
# Builds simavr 1.8 (into sim/out), the harness, and pty-baud.dylib for bridge.sh. Needs Homebrew libelf and PlatformIO's avr toolchain.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out"
avr="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}"
brew="$(brew --prefix)"
mkdir -p "$out"
[ -d "$out/simavr" ] || git clone -q --depth 1 --branch v1.8 https://github.com/buserror/simavr.git "$out/simavr"
# simavr counts dual-slope PWM modes as single-slope, which halves Timer1's 10 ms period (TimerOne uses mode 8).
timer="$out/simavr/simavr/sim/avr_timer.c"
grep -q 'dual-slope' "$timer" || sed -i.orig 's|^\(\t*\)p->tov_cycles = prescaler \* (top+1);|\1p->tov_cycles = prescaler * (top+1); /* dual-slope */\
\1if (p->wgm_op_mode_kind == avr_timer_wgm_pwm \|\| p->wgm_op_mode_kind == avr_timer_wgm_fc_pwm) p->tov_cycles = prescaler * 2 * top;|' "$timer"
grep -q 'dual-slope' "$timer"
# simavr counts a parity bit in every UART frame; the firmware's 8N1 has none, so bytes took 11 bit times, not 10.
uart="$out/simavr/simavr/sim/avr_uart.c"
sed -i.orig 's|+ 1 /\* parity \*/ +|+ 0 /* parity: 8N1 */ +|' "$uart"
grep -q 'parity: 8N1' "$uart"
make -s -C "$out/simavr/simavr" HOMEBREW_PREFIX="$brew" AVR_ROOT="$avr/avr/" AVR="$avr/bin/avr-" RELEASE=1 libsimavr >/dev/null
lib="$(ls -d "$out"/simavr/simavr/obj-*)"
mkdir -p "$out/include/simavr"
cp "$out"/simavr/simavr/sim/*.h "$out/include/simavr/"
mkdir -p "$out/include/simavr/avr" && cp "$out"/simavr/simavr/sim/avr/*.h "$out/include/simavr/avr/"
cp "$out"/simavr/simavr/sim_core_*.h "$out/include/simavr/" 2>/dev/null || true
cc -O2 -o "$here/harness" "$here/harness.c" -I"$out/include" -I"$out/include/simavr" -I"$brew/include" -L"$lib" -L"$brew/lib" -lsimavr -lelf -lm
cc -O2 -dynamiclib -o "$here/pty-baud.dylib" "$here/pty-baud.c"
echo "built $here/harness and $here/pty-baud.dylib"
