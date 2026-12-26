"""Lesson 11-c (why the adjoint weight): first-order estimates with three
weight functions w: the adjoint phi+, the flux phi itself, and w = 1.

drho_w = -<w, (dL - lambda dF) phi> / <w, F phi>. Only w = phi+ makes the
error of second order: its ratio to the exact worth tends to 1 as the
perturbation shrinks; the others tend to a wrong constant. Two-group
reflected slab, thermal absorber layer at the core centre and at the
reflector thermal peak (A-204, A-205).
"""
from __future__ import annotations

import numpy as np

from common import R, model
from homayoun.report import Report
from l_linearity import layer_mesh
from slabs import reflected

STRENGTHS = (0.001, 0.01, 0.1)


def weighted(sol, A2, F2, w):
    lam = 1.0 / sol["k"]
    num = w @ ((A2 - sol["A"] - lam * (F2 - sol["F"])) @ sol["phi"])
    return -num / (w @ (sol["F"] @ sol["phi"]))


# [start: solve]
def solve():
    mesh, (xl, xr), _ = reflected(2)
    s = model.solve(mesh)
    f2 = model.group(s["phi"], mesh, 1)[0]
    x = mesh.xc()
    peak = x[np.argmax(np.where(x > xr, f2, 0))]
    weights = {"phi+": s["phia"], "phi": s["phi"],
               "one": np.ones_like(s["phi"])}
    rows = []
    for where, x0 in (("core centre", (xl + xr) / 2), ("refl. peak", peak)):
        for d in STRENGTHS:
            m2 = layer_mesh(mesh, x0, R("ch11.thin_absorber")[0], d)
            p = model.perturb(s, m2)
            ratios = [weighted(s, p["A2"], p["F2"], w) / p["exact"]
                      for w in weights.values()]
            rows.append((where, d, p["exact"], *ratios))
    return list(weights), rows
# [end: solve]


def main():
    names, rows = solve()
    r = Report()
    r.line("Estimate / exact worth for three weight functions:")
    r.table(["layer", "dSa2", "exact drho"] + [f"w={n}" for n in names],
            [list(t) for t in rows], ["s", ".3f", ".3e", ".4f", ".4f", ".4f"])
    r.save("companion/ch11/expected/l_stationary.txt")


if __name__ == "__main__":
    main()
