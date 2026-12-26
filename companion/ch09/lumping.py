"""Chapter 9 lesson f: the lumping effect. Every layer of the HRR LEU cell is
scaled by the same factor (A-173): fewer and thicker plates with the same
volume fractions. f falls, p rises; k_inf has a maximum. Resonance
integral of the slab lattice with exact collision probabilities (NR in
energy) and collision-probability thermal flux. Teaching result, not a
design value."""
from __future__ import annotations

from math import log, sqrt

from scipy.optimize import minimize_scalar

import montecarlo as mc
from common import cell_widths, four_factor, meat_anl, model, reg, tau_moderator
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    meat = meat_anl("leu")
    rows = []
    for s in reg("ch09.lump_scales"):
        w = [x * s for x in cell_widths()]
        d = four_factor("leu", meat, widths=w)
        c = model.dancoff_slab(tau_moderator(meat, 1.0, True, w))
        rows.append((s, 2 * w[0] * 10, c, d["I"], d["f"], d["p"], d["k"]))

    def neg_k(s):
        w = [x * s for x in cell_widths()]
        return -four_factor("leu", meat, widths=w)["k"]
    best = minimize_scalar(neg_k, bounds=(0.25, 8.0), method="bounded",
                           options={"xatol": 1e-3})
    return rows, best.x, -best.fun
# [end: solve]


def main():
    rows, s_best, k_best = solve()
    r = Report()
    r.table(["scale", "meat mm", "C", "I_eff b", "f", "p", "k_inf"],
            [list(x) for x in rows],
            [".2f", ".3f", ".4f", ".2f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("scale of maximum k_inf", s_best, ".2f")
    r.kv("meat thickness at the maximum", 2 * cell_widths()[0] * 10 * s_best,
         ".2f", "mm")
    r.kv("maximum k_inf", k_best, ".4f")
    # the same comparison in the Monte Carlo (homogeneous cell against plates)
    from we1_kinf import homogenized
    hom = mc.find("results-core-box-fuels.txt", geo="cell", homog="1", skip="10")
    cell = mc.cell_leu()
    k1 = four_factor("leu", meat_anl("leu"))["k"]
    r.line()
    r.kv("ln k, homogeneous -> plates, four factors", log(k1 / homogenized(meat_anl("leu"))["k"]), "+.4f")
    r.kv("ln k, homogeneous -> plates, Monte Carlo", log(cell["k"] / hom["k"]), "+.4f")
    r.kv("  one standard error", sqrt((cell["se"] / cell["k"]) ** 2
                                      + (hom["se"] / hom["k"]) ** 2), ".4f")
    r.kv("k_inf of the homogeneous cell, Monte Carlo", hom["k"], ".4f")
    r.save("companion/ch09/expected/lumping.txt")
    write_csv("diagrams/data/ch09-lumping.csv", ["t_mm", "f", "p", "k"],
              [[x[1], x[4], x[5], x[6]] for x in rows])


if __name__ == "__main__":
    main()
