#!/usr/bin/env python3
"""Cycles per function from a harness PROFILE file. usage: profile.py <elf> <profile> [lines] [top]"""
import bisect
import os
import subprocess
import sys

elf, prof = sys.argv[1], sys.argv[2]
lines = int(sys.argv[3]) if len(sys.argv) > 3 else 1
top = int(sys.argv[4]) if len(sys.argv) > 4 else 25
nm = os.path.expanduser(os.environ.get("AVR_TOOLCHAIN", "~/.platformio/packages/toolchain-atmelavr")) + "/bin/avr-nm"
syms = []
for row in subprocess.run([nm, "-n", "-C", elf], capture_output=True, text=True).stdout.splitlines():
    if row.startswith(" "):
        continue
    addr, kind, name = row.split(" ", 2)
    if kind.lower() in "tw":
        syms.append((int(addr, 16), name))
starts = [a for a, _ in syms]
line, main, tick = {}, {}, {}
for row in open(prof):
    pc, l, m, t = row.split()
    name = syms[bisect.bisect_right(starts, int(pc, 16)) - 1][1]
    line[name] = line.get(name, 0) + int(l)
    main[name] = main.get(name, 0) + int(m)
    tick[name] = tick.get(name, 0) + int(t)
for title, d in (("in a line", line), ("main loop between lines", main), ("timer tick", tick)):
    total = sum(d.values())
    print(f"== {title}: {total / 16e3 / lines:.3f} ms per line")
    for name, c in sorted(d.items(), key=lambda kv: -kv[1])[:top]:
        print(f"{100 * c / total:5.1f}% {c / 16e3 / lines:7.3f} ms  {name}")
