"""WE 7-4 (A): a water slab with a uniform source and an albedo boundary.
Analytic one-group solution phi = (S/Sa)(1 - C cosh(x/L)) with
-D dphi/dx = gamma phi at the faces, gamma = (1 - alpha)/(2(1 + alpha)),
for four surroundings; FD check. Writes diagrams/data/ch07-albedo-slab.csv."""
from __future__ import annotations

import math

import numpy as np

from common import ex, graphite_hrr, model, moderator
from homayoun.report import Report, write_csv


def surroundings():
    w = moderator("H2O")
    dg, _, lg = graphite_hrr()
    return [("vacuum (Marshak)", 0.0),
            ("water, semi-inf.", model.albedo_slab(w["D_cm"], w["L_cm"])),
            ("graphite 1.7, 30 cm",
             model.albedo_physical(dg, lg, ex("test_problems")["we4_graphite_cm"])),
            ("perfect reflector", 1.0)]


# [start: solve]
def profile(x, s, d, sa, half, alpha):
    ell = math.sqrt(d / sa)
    g = model.albedo_to_ratio(alpha)
    b = half / ell
    c = g / (d / ell * math.sinh(b) + g * math.cosh(b))
    return s / sa * (1 - c * np.cosh(x / ell)), c, ell


def solve():
    w = moderator("H2O")
    p = ex("albedo_slab")
    half, s = p["thickness_cm"] / 2, p["source_per_cm3_s"]
    d, sa = w["D_cm"], w["sigma_a_cm"]
    rows = []
    for name, alpha in surroundings():
        phi_c, c, ell = profile(0.0, s, d, sa, half, alpha)
        phi_e = profile(half, s, d, sa, half, alpha)[0]
        b = half / ell
        leak = c * ell * math.sinh(b) / half       # leakage / production
        mesh = model.Mesh("slab", [(half, 600, {"D": d, "sa": sa, "s": s})])
        fd = model.solve_fixed_source(mesh, "reflect", ("albedo", alpha))
        bc = ("albedo", alpha)
        fd_leak = model.boundary_current(mesh, fd, bc) / (s * half)
        rows.append((name, alpha, phi_c * sa / s, phi_e / phi_c, leak,
                     fd_leak))
    return half, s, rows
# [end: solve]


def main():
    half, s, rows = solve()
    r = Report()
    r.line("Water slab 30 cm, S uniform; phi in units of S/Sigma_a")
    r.table(["surroundings", "alpha", "phi(0)", "edge/ctr", "leak",
             "leak FD"], [list(x) for x in rows],
            ["s", ".4f", ".5f", ".4f", ".5f", ".5f"])
    r.save("companion/ch07/expected/we4_albedo_slab.txt")
    w = moderator("H2O")
    xs = np.linspace(0.0, half, 61)
    cols = [profile(xs, 1.0, w["D_cm"], w["sigma_a_cm"], half, a)[0]
            * w["sigma_a_cm"] for _, a in surroundings()]
    write_csv("diagrams/data/ch07-albedo-slab.csv", ["x", "a0", "aw", "ag", "a1"],
              [[x] + [float(c[i]) for c in cols] for i, x in enumerate(xs)])


if __name__ == "__main__":
    main()
