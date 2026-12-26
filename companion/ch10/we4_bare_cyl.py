"""WE 10-4 (N): the two-group bare cylinder solved numerically.

Fresh LEU fuel, R = 22.72 cm, H_ext = 76 cm (axial leakage D B_z^2).
Finite-volume solution with power iteration on five meshes, against the
analytic two-group k (eq-ch10-kbare with B^2 = (j0/R)^2 + (pi/H)^2);
observed order of convergence; the flux shape against J0 and the
constant spectral ratio phi2/phi1 of a bare homogeneous core.
"""
from __future__ import annotations

import numpy as np
from scipy.special import j0

from common import bz2, data, fuel, height_ext, model
from homayoun.report import Report


# [start: solve]
def solve():
    f = fuel("bu0")
    rad = data.reg("hrr.fuel_trap_radius_cm")
    b2 = model.cylinder_buckling(rad, height_ext())
    k_exact = model.k_bare(f, b2)
    s_exact = model.coupling(f, b2)
    rows = []
    for h in data.reg("ch10.mesh_cm"):
        sol = model.fd_solve([(f, rad)], "cyl", h, bz2(), "zero",
                             data.reg("ch10.tol_k"))
        shape = j0(model.J0_ZERO * sol.x / rad)
        dev = np.max(np.abs(sol.phi1 / sol.phi1[0] - shape / shape[0]))
        ratio = sol.phi2 / sol.phi1
        rows.append((h, sol.k, sol.k - k_exact, dev,
                     ratio.min(), ratio.max(), sol.iterations))
    order = model.richardson_order(rows[-3][1], rows[-2][1], rows[-1][1])
    return k_exact, s_exact, rows, order
# [end: solve]


def main():
    k_exact, s_exact, rows, order = solve()
    r = Report()
    r.line("Bare cylinder R = 22.72 cm, H_ext = 76 cm, fresh LEU")
    r.kv("analytic two-group k", k_exact, ".7f")
    r.kv("analytic phi2/phi1", s_exact, ".5f")
    r.line()
    r.table(["h cm", "k (FV)", "k - k_exact", "max |phi1 - J0|",
             "phi2/phi1 min", "max", "iter"],
            [[a, b, f"{c:+.2e}", f"{d:.1e}", e, g, n]
             for a, b, c, d, e, g, n in rows],
            [".4f", ".7f", "s", "s", ".5f", ".5f", "d"])
    r.line()
    r.kv("observed order (3 finest meshes)", order, ".2f")
    r.save("companion/ch10/expected/we4_bare_cyl.txt")


if __name__ == "__main__":
    main()
