#!/usr/bin/env python3
"""Checks the [PE:] peak fields against the per-tick chains.csv, replaying Axis::trackPeaks() in float32.

usage: peaks.py <out prefix>   (reads <prefix>.log, <prefix>.chains.csv and <prefix>.peaks.csv)
"""
import struct
import sys


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def arduino(x):
    """Print::printFloat(x, 2) in float32."""
    x = f32(x + f32(f32(0.5 / 10) / 10))
    whole = int(x)
    rest, digits = f32(x - whole), ""
    for _ in range(2):
        rest = f32(rest * 10)
        digits += str(int(rest))
        rest = f32(rest - int(rest))
    return f"{whole}.{digits}"


class Chain:
    def __init__(self):
        self.last, self.move, self.dir, self.known = None, 0, 0, False
        self.ahead = self.behind = 0.0

    def tick(self, sp, enc):
        if self.last is not None and sp != self.last:
            self.move = 1 if sp > self.last else -1
        self.last = sp
        err = f32(enc - sp)
        if self.move and err * self.move <= 0:
            self.dir, self.known = self.move, True
        if not self.dir:
            return
        ahead = f32(err * self.dir)
        self.ahead, self.behind = max(self.ahead, ahead), max(self.behind, -ahead)


def main():
    prefix = sys.argv[1]
    reports = [line.split("[PE:")[1].rstrip("]\n").split(",") for line in open(prefix + ".log") if "[PE:" in line]
    marks = [int(line) for line in open(prefix + ".peaks.csv")]
    rows = [[int(v) if i == 0 else f32(float(v)) for i, v in enumerate(line.split(","))] for line in open(prefix + ".chains.csv")]
    chains, k, compared, equal, missed, gap, first_bad = (Chain(), Chain()), 0, 0, 0, 0, 0.0, None
    peak_max = [0.0] * 4
    for n, (mark, fields) in enumerate(zip(marks, reports)):
        known = all(c.known for c in chains)
        for c in chains:
            c.ahead = c.behind = 0.0
        while k < len(rows) and rows[k][0] < mark:
            chains[0].tick(rows[k][1], rows[k][2])
            chains[1].tick(rows[k][4], rows[k][5])
            k += 1
        if not known or not rows or mark < rows[0][0] or k == len(rows):
            continue
        want = [arduino(v) for c in chains for v in (c.ahead, c.behind)]
        compared += 1
        if want == fields[7:11]:
            equal += 1
        elif first_bad is None:
            first_bad = (n, fields, want)
        peak_max = [max(a, float(b)) for a, b in zip(peak_max, fields[7:11])]
        # what the snapshot errors show against the peaks
        worst = max(float(fields[7 + i]) for i in range(4))
        shown = max(abs(float(fields[0])), abs(float(fields[1])))
        if worst - shown > 0.05:
            missed += 1
            gap = max(gap, worst - shown)
    print(f"{compared} reports compared, peaks equal to the per-tick replay in {equal}"
          + (f"; first mismatch report {first_bad[0]}: got {first_bad[1][7:]} want {first_bad[2]}" if first_bad else ""))
    print("max over reports: lAhead {:.2f} lBehind {:.2f} rAhead {:.2f} rBehind {:.2f}".format(*peak_max))
    print(f"reports whose peak exceeds both snapshot errors by > 0.05 mm: {missed} (largest gap {gap:.2f} mm)")


if __name__ == "__main__":
    main()
