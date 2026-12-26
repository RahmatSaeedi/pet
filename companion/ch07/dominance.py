"""Lesson i-power: the dominance ratio of bare U-235/graphite slabs
(Lamarsh Example 6.8 composition) and the number of power iterations it
costs, with a symmetric first guess (k3/k1 rules) and with every neutron
started in the left tenth (k2/k1 rules)."""
from __future__ import annotations

import math

import numpy as np

from common import lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report

A_EXT = [300.0, 600.0, 1200.0, 2400.0]
TOL = 1e-6


# [start: solve]
def solve():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    mat = {"D": c["D"], "sa": c["sa"], "nusf": c["nusf"]}
    rows, sided = [], []
    for a in A_EXT:
        k1, k2, k3 = (model.slab_mode_k(c["nusf"], c["sa"], c["D"], a, n)
                      for n in (1, 2, 3))
        d_full, d_sym = k2 / k1, k3 / k1
        predicted = math.log(TOL) / math.log(d_sym)
        half = a / 2                  # extrapolated half: phi = 0 there
        mesh = model.Mesh("slab", [(half, 200, mat)])
        res = model.power_iteration(mesh, "reflect", "zero",
                                    tol_k=1.0, tol_s=TOL)
        e = res["err_hist"]
        observed = e[-1] / e[-2]              # asymptotic error ratio
        rows.append((a, a / math.sqrt(c["L2"]), k1, d_full, d_sym,
                     observed, predicted, res["it"]))
        full = model.Mesh("slab", [(a, 400, mat)])
        left = np.where(full.x < a / 10, 1.0, 1e-9)
        res = model.power_iteration(full, "zero", "zero", tol_k=1.0,
                                    tol_s=TOL, phi0=left)
        e = res["err_hist"]
        sided.append((a, d_full, e[-1] / e[-2], res["it"]))
    return rows, sided
# [end: solve]


def main():
    rows, sided = solve()
    r = Report()
    r.line("Bare slab, flat start, symmetric half (only odd modes)")
    r.table(["a_ext cm", "a/L", "k1", "k2/k1", "k3/k1", "obs", "ln/ln",
             "it FD"], [list(x) for x in rows],
            [".0f", ".1f", ".5f", ".5f", ".5f", ".5f", ".0f", "d"])
    r.line("obs = observed error ratio of the last two iterations;")
    r.line("ln/ln = ln(1e-6)/ln(k3/k1), iterations for a 1e-6 reduction")
    r.line()
    r.line("Same slabs, whole width, first source in the left tenth")
    r.table(["a_ext cm", "k2/k1", "obs", "it FD"], [list(x) for x in sided],
            [".0f", ".5f", ".5f", "d"])
    r.save("companion/ch07/expected/dominance.txt")


if __name__ == "__main__":
    main()
