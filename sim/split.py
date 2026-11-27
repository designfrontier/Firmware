#!/usr/bin/env python3
"""Splits a harness run's job time into moving and stopped between moves, against the gcode's time at its feeds.

usage: split.py <trace.csv> <job.gcode> [max feed mm/min] [max Z mm/min]
Stopped is each gap between moves beyond the one 10 ms tick that continuous motion takes; at feed assumes no
acceleration, the 3D length at min(F, max feed), slowed so Z stays under its maximum, as stock 51.292 does.
"""
import math
import re
import sys

HZ = 16e6
TICK = 0.01
WORD = re.compile(r"([A-Z])([-+]?[0-9.]+)")


def at_feed(path, max_feed, max_z):
    x = y = z = 0.0
    feed, mode, total = max_feed, "1", 0.0
    for line in open(path):
        vals = dict(WORD.findall(line))
        motion = re.search(r"G0*([0-3])(?![0-9.])", line)
        mode = motion.group(1) if motion else mode
        if "F" in vals:
            feed = float(vals["F"])
        if not any(k in vals for k in "XYZ"):
            continue
        nx, ny, nz = (float(vals.get(k, v)) for k, v in zip("XYZ", (x, y, z)))
        f = min(max_feed if mode == "0" else feed, max_feed)
        length = math.dist((x, y, z), (nx, ny, nz))
        if mode in "23" and ("I" in vals or "J" in vals):
            cx, cy = x + float(vals.get("I", 0)), y + float(vals.get("J", 0))
            sweep = math.atan2(ny - cy, nx - cx) - math.atan2(y - cy, x - cx)
            sweep = sweep % (2 * math.pi) if mode == "3" else -sweep % (2 * math.pi)
            sweep = sweep or 2 * math.pi
            length = math.hypot(sweep * math.hypot(x - cx, y - cy), nz - z)
        total += max(length / f, abs(nz - z) / max_z) * 60
        x, y, z = nx, ny, nz
    return total


def main():
    trace, job = sys.argv[1], sys.argv[2]
    max_feed = float(sys.argv[3]) if len(sys.argv) > 3 else 800
    max_z = float(sys.argv[4]) if len(sys.argv) > 4 else 12.6 * 24
    first = last = prev_step = None
    moving = stopped = 0.0
    moves = 0
    move_first = None
    for row in open(trace):
        cycle, kind = int(row.split(",", 1)[0]), row.rstrip()[-1]
        if first is None:
            first = cycle
        if kind == "s":
            if move_first is None:
                move_first = cycle
                if prev_step is not None:
                    stopped += max(0.0, (cycle - prev_step) / HZ - TICK)
            prev_step = cycle
        elif kind == "e" and move_first is not None:
            moving += (prev_step - move_first) / HZ + TICK
            moves += 1
            move_first = None
            last = cycle
    total = (last - first) / HZ
    ideal = at_feed(job, max_feed, max_z)
    print(f"job {total:.1f} s: moving {moving:.1f} s, stopped between moves {stopped:.1f} s"
          f" ({1000 * stopped / max(moves - 1, 1):.1f} ms per move, {moves} moves)")
    print(f"at feed, no acceleration: {ideal:.1f} s; moving beyond that {moving - ideal:.1f} s")


main()
