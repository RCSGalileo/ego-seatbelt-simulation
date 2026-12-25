# SPDX-License-Identifier: MIT
"""Check the full trajectory, including the last frame, with the standard library."""
import csv
import math
from pathlib import Path


def check(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    peak_strain = peak_force = 0
    with Path("build/motion.csv").open(newline="") as stream:
        data = csv.reader(stream)
        check(next(data) == "frame,row,col,x_m,y_m,z_m,normal_N".split(","), "header")
        for f in range(121):
            p = []
            for i in range(51):
                for j in range(5):
                    row = next(data)
                    check(list(map(int, row[:3])) == [f, i, j], "missing node or frame")
                    x, y, z, force = map(float, row[3:])
                    check(all(map(math.isfinite, (x, y, z, force))), "nonfinite")
                    check(math.hypot(x, y) > .0505, "node entered drum")
                    if not i:
                        check(abs(x+.15) < 1e-9 and abs(y-.056) < 1e-9, "fixed end moved")
                    p.append((x, y, z))
                    if i:
                        strain = abs(math.dist(p[-1], p[-6])/.006 - 1)
                        peak_strain = max(peak_strain, strain)
            peak_force = max(peak_force, force)
            if f == 15:
                sag = .056 - p[127][1]
                check(.004 < sag < .006, "no gravitational settling")
            if f >= 102:
                check(p[-3][1] < -.065 and 0.1 < force < 5, "lost final drum contact")
        check(next(data, None) is None, "unexpected extra frames")
    check(peak_strain < .005 and peak_force < 6, "excess stretch or contact load")
    print(f"PASS  {f+1} frames | sag {sag*1000:.3f} mm | "
          f"peak axial strain {peak_strain:.4%} | peak normal sum {peak_force:.3f} N")


if __name__ == "__main__":
    main()
