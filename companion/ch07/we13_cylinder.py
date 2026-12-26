"""WE 7-13 (N): the HRR-size cylinder by finite differences. Radial
cylindrical FD with the axial leakage D B_z^2 added to absorption (8 cm
axial savings), fresh-LEU one-group constants of WE 7-10; radial
peak-to-average and k against the analytic values of WE 7-3 and WE 7-10,
for a bare radial surface and for 8 cm radial savings, refining meshes."""
from __future__ import annotations

import numpy as np

from common import data, model
import we3_peaking
import we10_hrr_bare
from homayoun.report import Report

CELLS = [10, 20, 40, 80, 160]


# [start: solve]
def solve():
    r, h = we3_peaking.hrr_cylinder()
    c = we10_hrr_bare.collapse("fuel_leu_bu0")
    d8 = data.reg("hrr.axial_reflector_savings_cm")
    dd, sa = 1.0, 1.0 / c["M2"]                 # D/Sa = M^2 (scale-free)
    bz2 = model.buckling("slab", h + 2 * d8)
    mat = {"D": dd, "sa": sa + dd * bz2, "nusf": c["kinf"] * sa}
    rows = []
    for d_r in (0.0, d8):
        rad_an, _ = model.fcyl_average_factors(r, h, d_r)
        k_an = model.k_one_group(c["kinf"] * sa, sa, dd,
                                 model.buckling("fcyl", r + d_r, h + 2 * d8))
        for n in CELLS:
            regions = [(r, n, mat)]
            if d_r > 0:                            # r falls on a cell edge
                regions.append((d_r, max(2, round(n * d_r / r)), mat))
            mesh = model.Mesh("cyl", regions)
            res = model.power_iteration(mesh, "reflect", "zero", tol_k=1e-12)
            inside = np.arange(mesh.n) < n
            v = mesh.volumes()[inside]
            phi = res["phi"][inside]
            centre = 1.5 * res["phi"][0] - 0.5 * res["phi"][1]
            q = centre / (np.sum(phi * v) / np.sum(v))
            rows.append((d_r, n, q, 1 / rad_an, res["k"], k_an))
    return c["M2"], c["kinf"], rows
# [end: solve]


def main():
    m2, kinf, rows = solve()
    rep = Report()
    rep.kv("M2, fresh LEU (WE 7-10)", m2, ".1f", "cm2")
    rep.kv("k_inf, fresh LEU (WE 7-10)", kinf, ".4f")
    rep.line()
    rep.table(["d_r cm", "cells", "Q_r FD", "Q_r exact", "k FD", "k exact"],
              [list(x) for x in rows], [".2f", "d", ".4f", ".4f", ".5f", ".5f"])
    rep.save("companion/ch07/expected/we13_cylinder.txt")


if __name__ == "__main__":
    main()
