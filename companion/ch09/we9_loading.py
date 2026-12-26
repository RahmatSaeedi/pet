"""WE 9-9 (D): how far can the uranium loading of an LEU element be raised?
k_inf of the LEU cell versus the U-235 mass per element (A-169; meat volume
fixed, Al from the ANL-based line of WE 9-3) three ways: the four factors, the
same with epithermal absorption in U-235 (A-176), and the Monte Carlo points
(uranium scaled, Al of the meat kept). Where each has its maximum, how it stands
to the HEU cell, and the uranium density of the benchmark loading set against
published fuel limits (TECDOC-233, TECDOC-643 Vol. 1, Turkoglu et al. 2019)."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize_scalar

import montecarlo as mc
from common import (bell_fit, cell_widths, four_factor, i_u235, mass, meat_anl, model,
                    nu235, reg, v_meat, with_u235, xi_sigma_v)
from homayoun.report import Report, write_csv
from we3_enrichment import al_fit


def meat_at(enr, m235, fit):
    """Meat atom densities for m235 g of U-235 per element at the given
    (fixed, benchmark) enrichment; Al from the straight line of WE 9-3."""
    a, b = fit
    rho_u = m235 / enr / v_meat()
    n5 = m235 / mass("U-235") * model.NA24 / v_meat()
    n8 = (m235 / enr - m235) / mass("U-238") * model.NA24 / v_meat()
    return {"N5": n5, "N8": n8, "NAl": a * rho_u + b}, rho_u


def mc_loading() -> list[tuple[float, float, float]]:
    """Monte Carlo points: (g U-235 per element, k_inf, one standard error)."""
    m0 = float(reg("hrr.u235_per_standard"))
    return sorted((m0 * float(r["opt"]["m"]), r["k"], r["se"])
                  for r in mc.runs(mc.LOADING_FILE) if "m" in r["opt"])


# [start: solve]
def solve():
    fit, a = al_fit()[0], bell_fit()
    enr = reg("hrr.enrichment") / 100.0

    def k_of(m):
        """(four factors, the same with epithermal U-235) at m grams."""
        meat = meat_at(enr, m, fit)[0]
        d = four_factor("leu", meat, bell=a)
        return d["k"], with_u235(d, meat)
    lo, hi, n = reg("ch09.loading_scan_g")
    scan = [(m, m / enr / v_meat(), *k_of(m)) for m in np.linspace(lo, hi, int(n))]
    top = minimize_scalar(lambda m: -k_of(m)[1], bounds=(lo, 900.0), method="bounded",
                          options={"xatol": 0.5})
    h = four_factor("heu", bell=a)
    k_heu = (h["k"], with_u235(h, meat_anl("heu"), fuel="heu"))
    pts = mc_loading()
    c = np.polyfit([x[0] for x in pts[1:]], [x[1] for x in pts[1:]], 2)
    mc_top = -c[1] / (2 * c[0])
# [end: solve]
    m_bm = float(reg("hrr.u235_per_standard"))
    q80 = reg("leu_fuels.qualified_1980")
    dens = reg("leu_fuels.u_density")
    fuels = [("UAlx-Al (1980)", q80[1]),
             ("U3O8-Al (1992)", reg("leu_fuels.u3o8_1992")),
             ("U3Si2-Al", reg("leu_fuels.u3si2_qualified")),
             ("U-7Mo/Al", dens[1]), ("U-10Mo monolithic", dens[2])]
    heu_mc = mc.find("results-core-box-fuels.txt", geo="cell", fuel="heu", skip="10")
    cell = mc.cell_leu()
    return {"scan": scan, "k_bm": k_of(m_bm), "k_heu": k_heu, "top": (top.x, -top.fun),
            "mc": pts, "mc_top": (mc_top, float(np.polyval(c, mc_top))), "mc_bm": cell["k"],
            "mc_heu": (heu_mc["k"], heu_mc["se"]), "rho_bm": m_bm / enr / v_meat(),
            "rho_top": mc_top / enr / v_meat(), "fuels": fuels, "k_low": k_of(reg("hrr_lattice.heu_spec")[1])}


def main():
    v = solve()
    r = Report()
    r.line("k_inf of the LEU cell against the U-235 mass per element")
    r.table(["U-235 g", "gU/cm3", "four factors", "+ epi. U-235"],
            [list(x) for x in v["scan"][::6]], [".0f", ".3f", ".4f", ".4f"])
    r.line()
    r.table(["U-235 g", "Monte Carlo", "1 std. error"], [list(x) for x in v["mc"]],
            [".0f", ".4f", ".4f"])
    r.line()
    r.kv("maximum with epithermal U-235", f"{v['top'][0]:.0f} g, k_inf = {v['top'][1]:.4f}")
    r.kv("maximum of the Monte Carlo points", f"{v['mc_top'][0]:.0f} g, k_inf = {v['mc_top'][1]:.4f}")
    r.kv("uranium density there", v["rho_top"], ".2f", "gU/cm3")
    r.line()
    r.line("The HEU cell (280 g) and what 110 g more U-235 gives back to LEU")
    sets = [("four factors", v["k_heu"][0], v["k_low"][0], v["k_bm"][0]),
            ("+ epi. U-235", v["k_heu"][1], v["k_low"][1], v["k_bm"][1]),
            ("Monte Carlo", v["mc_heu"][0], v["mc"][0][1], v["mc_bm"])]
    r.table(["method", "HEU 280 g", "LEU 280 g", "LEU 390 g", "lost %", "back %", "back/lost"],
            [[n, h, a, b, 100 * (1 - a / h), 100 * (b - a) / h, (b - a) / (h - a)]
             for n, h, a, b in sets], ["s", ".4f", ".4f", ".4f", ".1f", ".1f", ".2f"])
    r.line()
    fit, a = al_fit()[0], bell_fit()
    rows = []
    for g in (280.02, 390.0, 700.0):
        d = four_factor("leu", meat_at(reg("hrr.enrichment") / 100.0, g, fit)[0], bell=a)
        rows.append([g, d["eta"], d["f"], d["p"], d["eps"], d["k"]])
    r.line("Four factors of the LEU cell at three loadings")
    r.table(["U-235 g", "eta", "f", "p", "eps", "k_inf"], rows, [".0f"] + [".4f"] * 5)
    r.line()
    i5, fis = i_u235("leu")
    rows = []
    for g in (390.0, 700.0):
        meat = meat_at(reg("hrr.enrichment") / 100.0, g, fit)[0]
        d = four_factor("leu", meat, bell=a)
        s8, s5 = meat["N8"] * d["I"], meat["N5"] * i5
        x = xi_sigma_v(meat)
        p2 = math.exp(-(s8 + s5) * cell_widths()[0] / x)
        rows.append([g, meat["N5"], meat["N8"], d["I"], s8, s5, x, p2, with_u235(d, meat)])
    r.line("Epithermal absorption in both isotopes: the numbers of WE 9-9")
    r.kv("integral of U-235, held constant", i5, ".1f", "b")
    r.kv("new neutrons per absorption there", nu235() * fis, ".3f")
    r.table(["g", "N5", "N8", "I8, b", "N8 I8", "N5 I5", "slowing", "p both", "k_inf"], rows,
            [".0f", ".6f", ".6f", ".2f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("uranium density at 390 g", v["rho_bm"], ".2f", "gU/cm3")
    r.line("Published uranium-density limits of plate fuels (gU/cm3)")
    r.table(["fuel", "gU/cm3", "390 g fits?"],
            [[n, x, "yes" if x >= v["rho_bm"] else "no"] for n, x in v["fuels"]], ["s", ".2f", "s"])
    r.save("companion/ch09/expected/we9_loading.txt")
    write_csv("diagrams/data/ch09-fuels.csv", ["m", "rho", "k", "k5"], [list(x) for x in v["scan"]])
    write_csv("diagrams/data/ch09-mc-loading.csv", ["m", "k", "se"], [list(x) for x in v["mc"]])
    lim = [x for n, x in v["fuels"]]
    write_csv("diagrams/data/ch09-fuels-marks.csv",
              ["l1", "l2", "l3", "l4", "kheu", "rbm", "kbm"],
              [lim[:4] + [v["mc_heu"][0], v["rho_bm"], v["mc_bm"]]])


if __name__ == "__main__":
    main()
