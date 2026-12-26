"""WE 9-10 (A): Doppler effect of the HRR fuel. U-238 effective resonance
integral of the LEU and HEU lattices at the fuel temperatures of the ANL
study (TECDOC-643 G-1 Table 6), the change of p and the reactivity change
it gives (k proportional to p; nothing else changes with fuel
temperature), compared with the ANL core results and the registered
Doppler coefficient. Like with like: the cell change is Delta ln k_inf =
Delta ln p and the core change is Delta ln k_eff = ln(k/k_38) from the ANL
k values, both printed in percent (mk is kept for Delta rho). Also the
cell slope over Chapter 8's range 293.6 -> 600 K."""
from __future__ import annotations

import math

from common import i_eff_exact, meat_anl, model, p_resonance, reg
from homayoun.report import Report


# [start: solve]
def solve():
    out = {}
    for fu in ("leu", "heu"):
        meat = meat_anl(fu)
        rows = []
        for t_c, k_anl in reg(f"hrr_lattice.fuel_temp_{fu}"):
            i = i_eff_exact(meat, t_c + 273.15)
            rows.append((t_c, i, p_resonance(meat, i), k_anl))
        ref = next(x for x in rows if x[0] == 38)
        tab = []
        for t_c, i, p, k in rows:
            d_cell = math.log(p / ref[2])         # Delta ln k_inf = Delta ln p
            d_anl = math.log(k / ref[3])          # Delta ln k_eff of the core
            ratio = d_cell / d_anl if t_c != 38 else "-"
            tab.append((t_c, i, p, d_cell * 1e2, d_anl * 1e2, ratio))
        out[fu] = tab
    leu = {x[0]: x for x in out["leu"]}
    slope = (leu[50][3] - leu[38][3]) / 12.0 * 1e-2      # per degree C
    kl = dict(reg("hrr_lattice.fuel_temp_leu"))
    anl_lnk = math.log(kl[50] / kl[38]) / 12.0
    anl_rho = (model.rho_from_k(kl[50]) - model.rho_from_k(kl[38])) / 12.0
    meat = meat_anl("leu")
    t1, t2 = (float(reg("slowing08.temperature_K")),
              float(reg("slowing08.doppler_hot_K")))
    p1 = p_resonance(meat, i_eff_exact(meat, t1))
    p2 = p_resonance(meat, i_eff_exact(meat, t2))
    ch8 = (p2 - p1) / p1 / (t2 - t1)      # Chapter 8's definition
    return out, slope, anl_lnk, anl_rho, reg("hrr.alpha_doppler"), (t1, t2, ch8)
# [end: solve]


def main():
    out, slope, anl_lnk, anl_rho, alpha, (t1, t2, ch8) = solve()
    r = Report()
    for fu in ("leu", "heu"):
        r.line(f"{fu.upper()}: Delta ln k relative to 38 C (percent)")
        r.table(["T C", "I_eff b", "p", "cell", "ANL core", "cell/ANL"],
                [list(x) for x in out[fu]],
                [".0f", ".3f", ".6f", "+.4f", "+.4f", ".3f"])
        r.line()
    r.kv("LEU cell, d ln k/dT, 38 -> 50 C", slope, ".3e", "1/C")
    r.kv("ANL core, d ln k/dT, 38 -> 50 C", anl_lnk, ".3e", "1/C")
    r.kv("  cell / ANL core", slope / anl_lnk, ".3f")
    r.kv("ANL core, d rho/dT, 38 -> 50 C", anl_rho, ".3e", "1/C")
    r.kv("ANL published coefficient", alpha, ".3e", "1/C")
    r.kv(f"LEU cell, dp/p/dT, {t1:g} -> {t2:g} K", ch8, ".3e", "1/K")
    r.save("companion/ch09/expected/we10_doppler.txt")


if __name__ == "__main__":
    main()
