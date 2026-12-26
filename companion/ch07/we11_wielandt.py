"""WE 7-11 (N): cost of power iteration in a loosely coupled core and the
Wielandt shift. Bare U-235/graphite slab of extrapolated thickness 2400 cm
(Example 6.8 composition, 61 diffusion lengths): iterations to a 1e-6
source change for several shifts, with the predicted ratio
(1/k1 - 1/ks)/(1/k3 - 1/ks) for a symmetric first guess; then the same
slab with every neutron started in the left tenth, where k2 takes the
place of k3."""
from __future__ import annotations

import math

import numpy as np

from common import ex, lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report

A_EXT = float(ex("test_problems")["we11_slab_cm"])
DELTAS = [None, 0.20, 0.05, 0.02, 0.005]


# [start: solve]
def solve():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    mat = {"D": c["D"], "sa": c["sa"], "nusf": c["nusf"]}
    k1, k2, k3 = (model.slab_mode_k(c["nusf"], c["sa"], c["D"], A_EXT, n)
                  for n in (1, 2, 3))
    half = A_EXT / 2                 # extrapolated half: phi = 0 there
    mesh = model.Mesh("slab", [(half, 400, mat)])
    rows = []
    for dk in DELTAS:
        ks = None if dk is None else k1 + dk
        mu = 0.0 if ks is None else 1.0 / ks
        pred = (1 / k1 - mu) / (1 / k3 - mu)
        res = model.power_iteration(mesh, "reflect", "zero", tol_k=1.0,
                                    tol_s=1e-6, shift=ks)
        e = res["err_hist"]
        rows.append(("none" if ks is None else f"k1+{dk:g}", pred,
                     e[-1] / e[-2], res["it"], res["k"]))
    full = model.Mesh("slab", [(A_EXT, 800, mat)])
    left = np.where(full.x < A_EXT / 10, 1.0, 1e-9)
    sided = []
    for dk in (None, 0.02):
        ks = None if dk is None else k1 + dk
        mu = 0.0 if ks is None else 1.0 / ks
        pred = (1 / k1 - mu) / (1 / k2 - mu)
        res = model.power_iteration(full, "zero", "zero", tol_k=1.0,
                                    tol_s=1e-6, shift=ks, phi0=left)
        e = res["err_hist"]
        sided.append(("none" if ks is None else f"k1+{dk:g}", pred,
                      e[-1] / e[-2], res["it"], res["k"]))
    return k1, k2, k3, rows, sided
# [end: solve]


def main():
    k1, k2, k3, rows, sided = solve()
    r = Report()
    r.kv("k1 (analytic)", k1, ".6f")
    r.kv("k2 (analytic)", k2, ".6f")
    r.kv("k3 (analytic)", k3, ".6f")
    r.line()
    r.line("symmetric first guess (half slab)")
    r.table(["shift k_s", "ratio pred", "ratio obs", "iterations", "k"],
            [list(x) for x in rows], ["s", ".5f", ".5f", "d", ".6f"])
    r.line()
    r.line("first source in the left tenth (whole slab): k2 in place of k3")
    r.table(["shift k_s", "ratio pred", "ratio obs", "iterations", "k"],
            [list(x) for x in sided], ["s", ".5f", ".5f", "d", ".6f"])
    r.save("companion/ch07/expected/we11_wielandt.txt")


if __name__ == "__main__":
    main()
