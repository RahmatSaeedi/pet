"""Lesson 11-c/f: exact and first-order reactivity of a growing absorber.

Two-group water-reflected slab; a thin thermal absorber layer (A-205) at
the core centre, its extra Sigma_a2 swept over four decades. For each
strength: the re-solved (exact) drho, the exact perturbation formula
(perturbed flux, unperturbed adjoint) and the first-order formula.
"""
from __future__ import annotations

import numpy as np

from common import R, model
from homayoun.report import Report, write_csv
from slabs import reflected


def layer_mesh(mesh, centre, width, dsa2):
    """Copy of the slab with an absorber layer [centre +- width/2]."""
    sel = model.layer_cells(mesh, centre, width)
    mats = list(mesh.mats)
    fuel = mats[mesh.imat[0][mesh.cell(centre)]]
    mats.append(model.add_absorption(fuel, (0.0, dsa2), "absorber"))
    im = mesh.imat.copy()
    im[0, sel] = len(mats) - 1
    return mesh.with_mats(imat=im, mats=mats)


# [start: solve]
def solve():
    mesh, (xl, xr), _ = reflected(2)
    base = model.solve(mesh)
    width = R("ch11.thin_absorber")[0]
    rows = []
    for d in R("ch11.absorber_sweep"):
        p = model.perturb(base, layer_mesh(mesh, (xl + xr) / 2, width, d))
        rows.append((d, p["exact"], p["formula"], p["first"],
                     p["first"] / p["exact"]))
    return base, width, rows
# [end: solve]


def main():
    base, width, rows = solve()
    r = Report()
    r.kv("k unperturbed", base["k"], ".6f")
    r.kv("absorber layer width", width, ".2f", "cm")
    r.table(["dSa2 1/cm", "exact drho", "exact formula", "first order",
             "first/exact"], [list(t) for t in rows],
            [".3g", ".4e", ".4e", ".4e", ".4f"])
    lo = rows[0]
    r.line()
    r.kv("relative error at the weakest layer", lo[4] - 1, ".2e")
    r.save("companion/ch11/expected/l_linearity.txt")
    write_csv("diagrams/data/ch11-linearity.csv", ["s", "exact", "first"],
              [[d, -e, -f] for d, e, _, f, _ in rows])


if __name__ == "__main__":
    main()
