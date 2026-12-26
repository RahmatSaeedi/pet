"""Lesson j-sn: classical source iteration for a slab 20 mean free paths
thick (reflecting centre, vacuum face, uniform source, S8 double-Gauss,
200 cells) for three scattering ratios c. The number of sweeps needed for
a 1e-6 change grows like ln(1e-6)/ln(c); the direct (response-matrix)
solution of the chapter's program is the reference."""
from __future__ import annotations

import math

import numpy as np

from common import sn
from homayoun.report import Report

C_LIST = [0.5, 0.9, 0.99]
TOL = 1.0e-6


# [start: solve]
def solve():
    rows = []
    for c in C_LIST:
        mat = {"st": 1.0, "ss": c, "s": 1.0}
        sl = sn.Slab([(20.0, 200, mat)], 8)
        phi_si, it = sl.source_iteration("reflect", tol=TOL)
        phi_dir = sl.fixed_source("reflect")
        diff = np.max(np.abs(phi_si - phi_dir)) / np.max(phi_dir)
        rows.append((c, it, math.log(TOL) / math.log(c), phi_dir[0],
                     1.0 / (1.0 - c), diff))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Source iteration, slab 20 mfp (half), S8, uniform source")
    r.table(["c", "sweeps", "ln/ln c", "phi(0)", "1/(1-c)", "SI vs direct"],
            [list(x) for x in rows],
            [".2f", "d", ".0f", ".4f", ".2f", ".1e"])
    r.save("companion/ch07/expected/lesson_j_iteration.txt")


if __name__ == "__main__":
    main()
