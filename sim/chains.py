#!/usr/bin/env python3
"""Following error, overshoot at stops and motor acceleration from a harness <prefix>.chains.csv.

usage: chains.py <chains.csv>, or chains.py [--from-move] <a.chains.csv> <b.chains.csv> to compare two runs tick by tick
"""
import sys

TICK = 0.01
BUCKETS = [(0, 2), (2, 5), (5, 10), (10, 1e9)]  # chain setpoint speed, mm/s
HOLD = 20  # ticks the setpoint must stay put for a stop to count


def chain(rows, i):
    sp = [r[i] for r in rows]
    enc = [r[i + 1] for r in rows]
    out = [r[i + 2] for r in rows]
    errs, by_bucket, saturated = [], {b: [] for b in BUCKETS}, 0
    for k in range(1, len(rows)):
        v = abs(sp[k] - sp[k - 1]) / TICK
        if v == 0:
            continue
        e = abs(enc[k] - sp[k])
        errs.append(e)
        by_bucket[next(b for b in BUCKETS if b[0] <= v < b[1])].append(e)
        saturated += abs(out[k]) >= 19.999
    overshoots = []
    for k in range(1, len(rows) - HOLD):
        step = sp[k] - sp[k - 1]
        if step == 0 or any(sp[j] != sp[k] for j in range(k + 1, k + HOLD + 1)):
            continue
        direction = 1 if step > 0 else -1
        end = k + 1
        while end < len(rows) and sp[end] == sp[k]:
            end += 1
        overshoots.append(max(0.0, max(direction * (enc[j] - sp[k]) for j in range(k, min(end, k + 300)))))
    vel = [(enc[k] - enc[k - 5]) / (5 * TICK) for k in range(5, len(rows))]
    accel = max((abs(vel[k] - vel[k - 5]) / (5 * TICK) for k in range(5, len(vel))), default=0)
    dout = max((abs(out[k] - out[k - 1]) for k in range(1, len(rows))), default=0)
    return errs, by_bucket, saturated, overshoots, accel, dout


def same(a, b):
    ticks = [{int(line.split(",")[0]) // 160000: line.rstrip().split(",")[1:7] for line in open(f)} for f in (a, b)]
    common = sorted(ticks[0].keys() & ticks[1].keys())
    differ = [t for t in common if ticks[0][t] != ticks[1][t]]
    print(f"{len(common)} ticks in both, {len(differ)} differ" + (f", the first at tick {differ[0]}" if differ else ""))


def same_from_move(a, b):
    """Tick by tick from each run's first setpoint change, for runs whose job starts on different ticks."""
    runs = []
    for f in (a, b):
        rows = [line.rstrip().split(",")[1:7] for line in open(f)]  # without 51.32's attached flags
        start = next(k for k in range(1, len(rows)) if (rows[k][0], rows[k][3]) != (rows[k - 1][0], rows[k - 1][3]))
        runs.append(rows[start - 1:])
    n = min(map(len, runs))
    setpoints = sum((x[0], x[3]) != (y[0], y[3]) for x, y in zip(*runs))
    differ = [k for k in range(n) if runs[0][k] != runs[1][k]]
    print(f"{n} ticks from the first move: setpoints differ in {setpoints}, setpoint/encoder/RPM rows in {len(differ)}"
          + (f", the first at tick {differ[0]}" if differ else ""))


def main():
    if sys.argv[1] == "--from-move":
        return same_from_move(sys.argv[2], sys.argv[3])
    if len(sys.argv) > 2:
        return same(sys.argv[1], sys.argv[2])
    rows = [[float(v) for v in line.split(",")[1:]] for line in open(sys.argv[1])]
    for name, i in (("left", 0), ("right", 3)):
        errs, by_bucket, saturated, overshoots, accel, dout = chain(rows, i)
        mean = sum(errs) / len(errs) if errs else 0
        print(f"{name}: moving ticks {len(errs)}, |error| mean {mean:.3f} max {max(errs, default=0):.3f} mm, "
              f"RPM request at the 20 limit {100 * saturated / max(1, len(errs)):.1f}%")
        print("  by speed " + ", ".join(
            f"{lo:g}-{hi:g} mm/s: {sum(e) / len(e):.3f}/{max(e):.3f} ({len(e)})".replace("-1e+09", "+")
            for (lo, hi), e in by_bucket.items() if e))
        print(f"  stops {len(overshoots)}, overshoot mean {sum(overshoots) / max(1, len(overshoots)):.3f} "
              f"max {max(overshoots, default=0):.3f} mm; encoder accel max {accel:.0f} mm/s^2 (50 ms windows), "
              f"max RPM request change {dout:.2f}/tick")


if __name__ == "__main__":
    main()
