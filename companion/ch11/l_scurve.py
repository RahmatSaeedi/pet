"""Lesson 11-e: integral and differential rod worth (the S-curve).

Axial 1D two-group model of the bare-equivalent core (height H + 2 delta,
phi = 0 at both ends) with the mean BOL fuel of the map and a transverse
buckling chosen so that k equals the 2D HRR model. Four rods are smeared
over the core cross-section (A-210). The exact worth at each insertion
depth is compared with the first-order sin^2 law (eq-ch11-scurve).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from common import R, model, hrr_solution, eir_fuel, axial
from homayoun.report import Report, write_csv


def mean_fuel():
    """Volume mean of the BOL map fuel (25 positions, CFEs at 25 %)."""
    from common import core_map, cfe, token_burnup, token_width
    parts = []
    for row in core_map():
        for t in row:
            if t not in "WGTC":
                parts.append((eir_fuel(token_burnup(t)), token_width(t)))
            elif t == "C":
                parts.append((cfe(R("ch11.cfe_burnup_pct")), 1.0))
    return model.blend("core", parts)


def axial_mesh(core, rodmat, depth, b2, h=0.5):
    H, delta = axial()
    Ht = H + 2 * delta
    nz = int(round(Ht / h))
    m = model.slab_mesh([(Ht, nz, core)])
    m.bz2 = b2
    if depth > 0:
        sel = m.xc() > Ht - depth
        mats = [core, rodmat]
        im = m.imat.copy()
        im[0, sel] = 1
        m = m.with_mats(imat=im, mats=mats)
    return m, Ht


# [start: solve]
def solve():
    k2d = hrr_solution()["k"]
    core = mean_fuel()
    f = R("ch11.axial_rod_area_fraction")
    dsa = tuple(f * d for d in R("ch11.rod_dsa"))
    rod = model.add_absorption(core, dsa, "rodded")
    def k_of(b):
        return model.solve(axial_mesh(core, rod, 0, b)[0], False)["k"]
    b2 = brentq(lambda b: k_of(b) - k2d, 1e-5, 0.05, xtol=1e-12)
    m0, Ht = axial_mesh(core, rod, 0, b2)
    s0 = model.solve(m0)
    rows = []
    for z in R("ch11.axial_depths_cm"):
        m1, _ = axial_mesh(core, rod, z, b2)
        p = model.perturb(s0, m1)
        rows.append((z, p["exact"], p["first"]))
    full = rows[-1][1]
    return k2d, b2, Ht, s0, rows, full
# [end: solve]


def main():
    k2d, b2, Ht, s0, rows, full = solve()
    r = Report()
    r.kv("k of the 2D model (target)", k2d, ".5f")
    r.kv("transverse buckling", b2, ".5e", "1/cm2")
    r.kv("equivalent height", Ht, ".1f", "cm")
    r.kv("full insertion, exact", full, ".4f")
    r.kv("full insertion, first order", rows[-1][2], ".4f")
    H, delta = axial()
    F = model.rod_integral_fraction
    r.line("depth is measured from the upper extrapolated boundary; the")
    top, bot = delta, Ht - delta
    r.line(f"active fuel is {top:.0f} to {bot:.0f} cm (0-{top:.0f} and "
           f"{bot:.0f}-{Ht:.0f} cm: reflector")
    r.line("savings zones, which a real rod does not travel)")
    r.kv("sin^2 law, first 10 cm of active core",
         F(top + 10, Ht) - F(top, Ht), ".4f")
    r.kv("sin^2 law, whole active core", F(bot, Ht) - F(top, Ht), ".4f")
    r.line()

    def active(z):
        za = z - delta
        return f"{za:.0f}" if 0 <= za <= H else "refl"
    r.table(["depth cm", "active cm", "exact drho", "fraction", "sin^2 law",
             "first order"],
            [[z, active(z), e + 0.0, e / full + 0.0, F(z, Ht),
              f1 / rows[-1][2] + 0.0]
             for z, e, f1 in rows], [".0f", "", ".4f", ".3f", ".3f", ".3f"])
    r.line()
    z = [t[0] for t in rows]
    r.kv("model, half of the active fuel",
         float(np.interp(delta + H / 2, z, [t[1] / full for t in rows])), ".3f", "", 42)
    p = R("hrr_control15.rod_positions_leu")        # published, three dimensions
    out, w = p["withdrawn_pct"], p["rel_out_pct"]
    r.kv("ANL 3D, bank of four rods", max(w), ".2f", "%", 42)
    r.kv("ANL 3D, half inserted, share of the worth", w[out.index(50)] / max(w), ".3f", "", 42)
    r.save("companion/ch11/expected/l_scurve.txt")
    zz = np.linspace(0, Ht, 77)
    write_csv("diagrams/data/ch11-scurve.csv", ["z", "law", "diff"],
              [[z, model.rod_integral_fraction(z, Ht),
                model.rod_differential_fraction(z, Ht) * Ht / 2] for z in zz])
    write_csv("diagrams/data/ch11-scurve-pts.csv", ["z", "frac"],
              [[z, e / full] for z, e, _ in rows])


if __name__ == "__main__":
    main()
