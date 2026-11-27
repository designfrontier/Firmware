#!/usr/bin/env bash
# Builds the production, simprobe and simlag ELFs of a commit in the arm64 Ubuntu image WebControl's release builds in,
# whose avr-gcc emits different code from the macOS one. Usage: docker-build.sh <out-dir> [commit, default v51.30].
# Writes <out-dir>/<env>.elf for each env and <out-dir>/megaatmega2560.hex.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
out="$(mkdir -p "${1:?usage: docker-build.sh <out-dir> [commit]}" && cd "$1" && pwd)"
commit="$(git -C "$root" rev-parse "${2:-v51.30}^{commit}")"
image=ubuntu:24.04@sha256:2198e4c65076e9cb0b3d695219df667c0e3b0072da64ca3c2648aca17dcecaf5

docker run --rm --platform linux/arm64 -v "$root/.git:/repo.git:ro" -v "$out:/out" "$image" bash -c '
  set -euo pipefail
  apt-get update -qq >/dev/null
  apt-get install -y -qq git python3 python3-venv ca-certificates >/dev/null
  git config --global --add safe.directory "*"
  git clone -q /repo.git /src && git -C /src checkout -q "$1"
  python3 -m venv /pio && /pio/bin/pip install -q platformio==6.1.16
  cd /src
  /pio/bin/pio pkg install -e megaatmega2560 -l arduino-libraries/Servo@1.2.2 >/dev/null
  for env in megaatmega2560 simprobe simlag; do
    /pio/bin/pio run -s -e "$env"
    cp ".pio/build/$env/firmware.elf" "/out/$env.elf"
  done
  cp .pio/build/megaatmega2560/firmware.hex /out/megaatmega2560.hex
  /root/.platformio/packages/toolchain-atmelavr/bin/avr-gcc --version | head -1 > /out/avr-gcc.txt' bash "$commit"
sha256sum "$out/megaatmega2560.hex" 2>/dev/null || shasum -a 256 "$out/megaatmega2560.hex"
