#!/usr/bin/env python3
"""Input rate, queue depth and setpoint speed of a numbered dense run, from the harness or bridge log and trace.

usage: dense.py <prefix> [feed mm/min]
"""
import math
import re
import sys

prefix = sys.argv[1]
feed = float(sys.argv[2]) if len(sys.argv) > 2 else 800
oks, queue = [], []
for line in open(prefix + ".log"):
    t, _, text = line.rstrip("\n").partition(" ")
    if text.startswith("ok N"):
        oks.append(float(t))
    elif text.startswith("[PE:"):
        queue.append((float(t), int(text[4:-1].split(",")[6])))
start, end = oks[0], oks[-1]
rate = max(sum(1 for u in oks[i:] if u < t + 1) for i, t in enumerate(oks))
during = [q for t, q in queue if start <= t <= end]
low = sum(1 for q in during if q <= 2)
steps = [r.split(",") for r in open(prefix + ".trace.csv") if r.rstrip().endswith(",s")]
speeds = []
for a, b in zip(steps, steps[1:]):
    if start * 16e6 <= int(b[0]) <= end * 16e6 and round((int(b[0]) - int(a[0])) / 160000) == 1:
        speeds.append(math.dist((float(a[1]), float(a[2])), (float(b[1]), float(b[2]))) / 0.01)
slow = sum(1 for v in speeds if v < feed / 60 / 2)
below = sum(1 for v in speeds if v < feed / 60 * 0.9)
print(f"lines {len(oks)} in {end - start:.2f} s: mean {len(oks) / (end - start):.1f}/s, max {rate}/s in 1 s; "
      f"queue <= 2 in {low}/{len(during)} reports ({100 * low / max(1, len(during)):.0f}%), min {min(during)}; "
      f"XY speed mean {sum(speeds) / len(speeds):.2f} mm/s, ticks under 90% of feed {below}, under half {slow} of {len(speeds)}")
