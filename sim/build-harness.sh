#!/usr/bin/env bash
# Builds simavr 1.8 (into sim/out) and the harness. Needs Homebrew libelf and PlatformIO's avr toolchain.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$here/out"
avr="${AVR_TOOLCHAIN:-$HOME/.platformio/packages/toolchain-atmelavr}"
brew="$(brew --prefix)"
mkdir -p "$out"
[ -d "$out/simavr" ] || git clone -q --depth 1 --branch v1.8 https://github.com/buserror/simavr.git "$out/simavr"
make -s -C "$out/simavr/simavr" HOMEBREW_PREFIX="$brew" AVR_ROOT="$avr/avr/" AVR="$avr/bin/avr-" RELEASE=1 libsimavr >/dev/null
lib="$(ls -d "$out"/simavr/simavr/obj-*)"
mkdir -p "$out/include/simavr"
cp "$out"/simavr/simavr/sim/*.h "$out/include/simavr/"
mkdir -p "$out/include/simavr/avr" && cp "$out"/simavr/simavr/sim/avr/*.h "$out/include/simavr/avr/"
cp "$out"/simavr/simavr/sim_core_*.h "$out/include/simavr/" 2>/dev/null || true
cc -O2 -o "$here/harness" "$here/harness.c" -I"$out/include" -I"$out/include/simavr" -I"$brew/include" -L"$lib" -L"$brew/lib" -lsimavr -lelf -lm
echo "built $here/harness"
