#!/usr/bin/env python3
"""A feed hold's stop against v^2/2a, its deceleration, and the held run's path against an uninterrupted one.

usage: hold.py <held prefix> <reference prefix> <job.gcode> <accel mm/s^2>
"""
import math
import re
import sys

from analyze import path, project

TICK = 0.01


def steps(prefix):
    rows = [r.strip().split(",") for r in open(prefix + ".trace.csv")]
    return [(int(r[0]), (float(r[1]), float(r[2]), float(r[3]))) for r in rows if r[4] == "s"]


def along(samples, segs):
    """Each setpoint's distance along the gcode path, its distance off it, and the longest step back."""
    starts = [0.0]
    for a, b, _ in segs:
        starts.append(starts[-1] + math.dist(a, b))
    seg_i, seg_t, out, off = 0, 0.0, [], 0.0
    for _, p in samples:
        best, best_j, best_t = None, seg_i, 0.0
        for j in range(seg_i, min(len(segs), seg_i + 400)):
            d, t = project(p, segs[j][0], segs[j][1])
            if (j > seg_i or t >= seg_t - 1e-4) and (best is None or d < best - 1e-6):
                best, best_j, best_t = d, j, t
        seg_i, seg_t = best_j, best_t
        off = max(off, best)
        out.append(starts[best_j] + best_t)
    back = max([0.0] + [out[k - 1] - out[k] for k in range(1, len(out))])
    return out, off, back


def cycle(prefix, what):
    for line in open(prefix + ".log"):
        found = re.search(rf">>> {what} at cycle (\d+)", line)
        if found:
            return int(found.group(1))
    return None


def released(chains, stopped, end):
    """When the motors let go after the stop, whether the setpoints held still, and when they took hold again."""
    free = [r for r in chains if stopped <= r[0] < end and r[7] == 0 and r[8] == 0]
    if not free:
        return "motors held throughout"
    still = all(r[1] == free[0][1] and r[4] == free[0][4] for r in free)
    after = next((r[0] for r in chains if r[0] >= end and r[7] == 1 and r[8] == 1), None)
    back = f"{(after - end) / 16e6:.3f} s after the ~" if after is not None else "NOT AGAIN"
    return (f"motors released {(free[0][0] - stopped) / 16e6:.3f} s after the stop, setpoints "
            f"{'still' if still else 'MOVED'} while released, attached again {back}")


def main():
    held, ref, job, accel = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    segs = list(path([l.strip() for l in open(job)], (0.0, 0.0, 0.0), 800))
    samples = steps(held)
    s, off, back = along(samples, segs)
    hold, resume = cycle(held, "hold"), cycle(held, "~")
    first = next(k for k, (c, _) in enumerate(samples) if c > hold)
    end = resume or samples[-1][0]
    if samples[first][0] > end:
        # A planner held before it moved takes no step until the ~
        print("held before it moved: no step until the ~")
        stopped = hold
    else:
        v0 = (s[first - 1] - s[first - 2]) / TICK if first >= 2 else 0.0
        stop = next(k for k in range(max(first, 1), len(s)) if s[k] == s[k - 1])
        stopped = samples[stop][0]
        decel = max([0.0] + [(s[k - 1] - s[k - 2] - (s[k] - s[k - 1])) / TICK**2 for k in range(max(first, 2), stop + 1)])
        moved = max([0.0] + [s[k] - s[stop] for k in range(stop, len(s)) if samples[k][0] < end])
        print(f"hold at {v0:.2f} mm/s: stopped {s[stop] - s[max(first - 1, 0)]:.3f} mm and {max(samples[stop - 1][0] - hold, 0) / 16e6:.3f} s "
              f"after it (v^2/2a {v0 * v0 / 2 / accel:.3f} mm, v/a {v0 / accel:.3f} s), max deceleration {decel:.1f} mm/s^2, "
              f"moved {moved:.4f} mm while held")
    chains = [[float(v) for v in r.split(",")] for r in open(held + ".chains.csv")]
    lag = max([0.0] + [max(abs(r[2] - r[1]), abs(r[5] - r[4])) for r in chains if hold <= r[0] < end])
    print(f"largest chain following error from the hold to {'the ~' if resume else 'the end'}: {lag:.3f} mm")
    print(released(chains, stopped, end))
    print(f"off the gcode path at most {off:.4f} mm, largest step back along it {back:.4f} mm")
    if ref:
        ref_samples = steps(ref)
        same = samples[-1][1] == ref_samples[-1][1]
        print(f"end {samples[-1][1]} {'same as' if same else 'DIFFERS from'} the uninterrupted run's, "
              f"path length {s[-1]:.4f} mm against {along(ref_samples, segs)[0][-1]:.4f} mm")


if __name__ == "__main__":
    main()
