#!/usr/bin/env python3
"""Checks a harness trace against the gcode it ran: path deviation, speed against feed, acceleration.

usage: analyze.py <trace.csv> <job.gcode> [accel mm/s^2] [max feed mm/min] [raw]
ANALYZE_FROM=<s> only checks acceleration after that simulated time.
raw skips matching to the gcode (stock firmware starts each move's Z from the encoder, so its
path is not the gcode's) and reports XY speeds between consecutive setpoints only.
"""
import math
import os
import re
import sys

TICK = 0.01
ARC_TOLERANCE = 0.01
WORD = re.compile(r"([A-Z])([-+]?[0-9.]+)")


def path(lines, start, max_feed):
    """Yields (a, b, feed mm/s) segments of the commanded path; arcs as the firmware's chords (ARC_TOLERANCE)."""
    x, y, z = start
    feed, mode, relative = max_feed, 0, False
    for line in lines:
        words = WORD.findall(line)
        gs = [int(float(v)) for k, v in words if k == "G"]
        vals = {k: float(v) for k, v in words if k != "G"}
        for g in gs:
            if g in (0, 1, 2, 3):
                mode = g
            relative = {90: False, 91: True}.get(g, relative)
        if not any(k in vals for k in "XYZ"):
            continue
        if "F" in vals:
            feed = vals["F"]
        nx, ny, nz = vals.get("X", x), vals.get("Y", y), vals.get("Z", z)
        if relative and mode in (0, 1):
            nx, ny, nz = x + vals.get("X", 0), y + vals.get("Y", 0), z + vals.get("Z", 0)
        f = min(max_feed if mode == 0 else feed, max_feed) / 60
        if mode in (2, 3) and ("I" in vals or "J" in vals):
            cx, cy = x + vals.get("I", 0), y + vals.get("J", 0)
            r = math.hypot(x - cx, y - cy)
            a0, a1 = math.atan2(y - cy, x - cx), math.atan2(ny - cy, nx - cx)
            theta = a1 - a0
            if mode == 3 and theta <= 0:
                theta += 2 * 3.1415
            if mode == 2 and theta >= 0:
                theta -= 2 * 3.1415
            chord = 2 * math.sqrt(ARC_TOLERANCE * (2 * r - ARC_TOLERANCE)) if r > ARC_TOLERANCE else 1e9
            n = max(1, math.ceil(abs(theta) * r / chord))
            px, py, pz = x, y, z
            for i in range(1, n + 1):
                a = a0 + theta * i / n
                q = (cx + r * math.cos(a), cy + r * math.sin(a), z + (nz - z) * i / n)
                if i == n:
                    q = (nx, ny, nz)
                yield (px, py, pz), q, f
                px, py, pz = q
        else:
            yield (x, y, z), (nx, ny, nz), f
        x, y, z = nx, ny, nz


def project(p, a, b):
    """Distance from p to segment ab, and how far along ab (mm) its nearest point is."""
    ab = [b[i] - a[i] for i in range(3)]
    ap = [p[i] - a[i] for i in range(3)]
    den = sum(c * c for c in ab)
    t = 0 if den == 0 else max(0, min(1, sum(ab[i] * ap[i] for i in range(3)) / den))
    return math.dist(p, [a[i] + ab[i] * t for i in range(3)]), t * math.sqrt(den)


def raw(samples):
    steps = [s for s in samples if s[2] == "s"]
    top, jump, prev = 0.0, 0.0, 0.0
    for k in range(1, len(steps)):
        if round((steps[k][0] - steps[k - 1][0]) / 160000) != 1:
            prev = 0.0
            continue
        v = math.dist(steps[k][1][:2], steps[k - 1][1][:2]) / TICK
        top, jump, prev = max(top, v), max(jump, abs(v - prev) / TICK), v
    print(f"samples {len(steps)}, XY: max setpoint speed {top:.2f} mm/s, max speed change between ticks {jump:.0f} mm/s^2")


def main():
    trace_file, job_file = sys.argv[1], sys.argv[2]
    accel = float(sys.argv[3]) if len(sys.argv) > 3 else 100
    max_feed = float(sys.argv[4]) if len(sys.argv) > 4 else 800
    rows = [r.strip().split(",") for r in open(trace_file)]
    samples = [(int(r[0]), (float(r[1]), float(r[2]), float(r[3])), r[4]) for r in rows]
    if len(sys.argv) > 5 and sys.argv[5] == "raw":
        return raw(samples)
    lines = [l.strip() for l in open(job_file)]
    segs = list(path(lines, (0.0, 0.0, 0.0), max_feed))
    starts = [0.0]
    for a, b, _ in segs:
        starts.append(starts[-1] + math.dist(a, b))
    steps, idle = [], set()
    for sample in samples:
        if sample[2] == "s":
            steps.append(sample)
        elif sample[2] == "i" and steps:
            idle.add(len(steps) - 1)
    seg_i, seg_t, worst, worst_at, over_tol = 0, 0.0, 0.0, None, 0
    along = []
    for c, p, kind in steps:
        # The nearest segment from the last one on, never going backwards: the path can retrace itself.
        best, best_j, best_t = None, seg_i, 0.0
        for j in range(seg_i, min(len(segs), seg_i + 400)):
            d, t = project(p, segs[j][0], segs[j][1])
            if (j > seg_i or t >= seg_t - 1e-4) and (best is None or d < best - 1e-6):
                best, best_j, best_t = d, j, t
        if best is None:
            best, best_t = project(p, segs[seg_i][0], segs[seg_i][1])
        seg_i, seg_t = best_j, best_t
        along.append((starts[best_j] + best_t, best_j))
        if best > worst:
            worst, worst_at = best, (round(c / 16e6, 3), p)
        if best > 0.02:
            over_tol += 1
    print(f"samples {len(steps)}, max distance from gcode path {worst:.4f} mm at {worst_at}, {over_tol} over 0.02 mm")

    over, max_ratio, max_dv, prev_v, stops, worst_dv = 0, 0.0, 0.0, None, [], None
    for k in range(1, len(steps)):
        gap = round((steps[k][0] - steps[k - 1][0]) / 160000)
        v = (along[k][0] - along[k - 1][0]) / TICK
        if gap != 1:
            prev_v = None
            continue
        # The feed limit is the slowest segment the tick touched.
        limit = min(segs[j][2] for j in range(along[k - 1][1], along[k][1] + 1))
        max_ratio = max(max_ratio, v / limit)
        if v > limit * 1.001:
            over += 1
        if steps[k][0] / 16e6 < float(os.environ.get("ANALYZE_FROM", 0)):
            prev_v = v
            continue
        if prev_v is not None and abs(v - prev_v) / TICK > max_dv:
            max_dv, worst_dv = abs(v - prev_v) / TICK, round(steps[k][0] / 16e6, 3)
        prev_v = v
        if k in idle:
            stops.append(v)
    print(f"max speed / feed {max_ratio:.4f}, ticks over feed {over}")
    print(f"max acceleration along the path {max_dv:.1f} mm/s^2 at {worst_dv} s (limit {accel})")
    if stops:
        print(f"speed on the last tick before each stop: max {max(stops):.3f} mm/s over {len(stops)} stops")


if __name__ == "__main__":
    main()
