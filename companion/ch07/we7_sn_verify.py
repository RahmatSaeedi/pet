"""WE 7-7 (N): verification of the chapter's S_N slab program against the
LA-13511 analytic benchmarks: k_eff at the exact critical half-thickness
for refining meshes and quadratures, and the normalized flux shape."""
from __future__ import annotations

import numpy as np

from common import ex, la13511, sn
from homayoun.report import Report

GRID = [tuple(g) for g in ex("test_problems")["we7_grid"]]


# [start: solve]
def k_at_rc(key, cells, angles):
    b = la13511(key)
    mat = {"st": b["sigma_t"], "ss": b["sigma_s"],
           "nusf": b["nu"] * b["sigma_f"]}
    sl = sn.Slab([(b["rc_slab"], cells, mat)], angles)
    k, phi = sl.k_eigen("reflect")
    return k, sl, phi


def solve():
    rows = []
    for key in ("PUa", "PUb", "Ua"):
        for cells, angles in GRID:
            k = k_at_rc(key, cells, angles)[0]
            rows.append((key, cells, angles, k, k - 1.0))
    shape = []
    for key in ("PUb", "Ua"):
        b = la13511(key)
        k, sl, phi = k_at_rc(key, 400, 16)
        x = np.array([0.0, 0.25, 0.5, 0.75]) * b["rc_slab"]
        f = np.interp(x, sl.x, phi)          # cell centres; centre extrapol.
        f0 = 1.5 * phi[0] - 0.5 * phi[1]     # flux at x = 0
        edge = 1.5 * phi[-1] - 0.5 * phi[-2]  # flux at x = rc
        for u, ref, val in zip((0.25, 0.5, 0.75, 1.0), b["flux_slab"],
                               list(f[1:] / f0) + [edge / f0]):
            shape.append((key, u, ref, val, val - ref))
    return rows, shape
# [end: solve]


def main():
    rows, shape = solve()
    r = Report()
    r.line("k_eff at the benchmark half-thickness (exact k = 1)")
    r.table(["case", "cells", "S_N", "k", "k - 1"], [list(x) for x in rows],
            ["s", "d", "d", ".7f", "+.1e"])
    r.line()
    r.line("Normalized scalar flux phi(x)/phi(0) (400 cells, S16)")
    r.table(["case", "x/rc", "LA-13511", "S_N", "difference"],
            [list(x) for x in shape], ["s", ".2f", ".7f", ".7f", "+.1e"])
    b = la13511("Ua")
    mat = {"st": b["sigma_t"], "ss": b["sigma_s"],
           "nusf": b["nu"] * b["sigma_f"]}
    k_full = sn.Slab([(b["rc_slab"], 200, mat)], 16, double=False).k_eigen(
        "reflect")[0]
    r.line()
    r.kv("Ua, 200 cells, S16 full-range Gauss", k_full, ".7f")
    r.save("companion/ch07/expected/we7_sn_verify.txt")


if __name__ == "__main__":
    main()
