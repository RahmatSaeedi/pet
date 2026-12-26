"""WE 9-3 (A): effect of lower enrichment on eta, p and f (and epsilon) for
the three benchmark fuels (HEU 280 g, MEU 320 g, LEU 390 g U-235 per
element), compared with the published ANL cell k_inf (TECDOC-233 F-1
Table 8) and the ASTRA four factors (TECDOC-233 App. G p. G-30).
Enrichment enters only as the given parameter of each published fuel (brief
section 3.2); no continuous scan in enrichment is made."""
from __future__ import annotations

import math

from common import FUELS, LABEL, anl_kinf, four_factor, leakage, meat_anl, model, reg
from common import uranium_density_of
from homayoun.report import Report


def al_fit():
    """N_Al of the meat versus its uranium density (g/cm3): straight line
    through the three ANL meats (dispersion: fuel displaces Al)."""
    xs_, ys_ = [], []
    for fu in FUELS:
        m = meat_anl(fu)
        xs_.append(uranium_density_of(m))
        ys_.append(m["NAl"])
    return model.linear_fit(xs_, ys_), xs_, ys_


# [start: solve]
def solve():
    rows = [(fu, four_factor(fu), anl_kinf(fu)) for fu in FUELS]
    fit, rx, ry = al_fit()
    ast = {k: reg(f"astra_g30.{k}") for k in ("eta", "f", "p", "eps", "kinf")}
    return rows, fit, ast
# [end: solve]


def main():
    rows, fit, ast = solve()
    r = Report()
    r.table(["fuel", "eta", "f", "p", "eps", "k_inf", "ANL", "diff"],
            [[LABEL[f], d["eta"], d["f"], d["p"], d["eps"], d["k"], k, d["k"] - k]
             for f, d, k in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", "+.4f"])
    r.line()
    h, l_ = rows[0][1], rows[2][1]
    r.line("LEU / HEU ratio of each factor (HRR model) and of k_inf (ANL)")
    r.table(["eta", "f", "p", "eps", "k model", "k ANL"],
            [[l_["eta"] / h["eta"], l_["f"] / h["f"], l_["p"] / h["p"],
              l_["eps"] / h["eps"], l_["k"] / h["k"], rows[2][2] / rows[0][2]]],
            [".4f"] * 6)
    r.line()
    lp = -math.log(l_["p"]) * h["I"] / l_["I"]
    r.kv("LEU with the resonance integral of HEU: p", math.exp(-lp), ".4f")
    r.kv("                                    k_inf", l_["k"] * math.exp(-lp) / l_["p"], ".4f")
    lk = leakage()
    r.kv("                                    k core", l_["k"] * math.exp(-lp) / l_["p"] * lk["P_FNL"] * lk["P_TNL"], ".4f")
    r.kv("ratio of -ln p, LEU / HEU", math.log(l_["p"]) / math.log(h["p"]), ".1f")
    r.line()
    r.line("ASTRA (published): 45 % / 93 % at 280 g U-235 per element")
    r.table(["eta", "f", "p", "eps", "k_inf"],
            [[ast[k][1] / ast[k][0] for k in ("eta", "f", "p", "eps", "kinf")]],
            [".4f"] * 5)
    r.line()
    r.kv("N_Al(meat) = a rho_U + b: a", fit[0], ".5f", "per g/cm3")
    r.kv("                            b", fit[1], ".5f")
    r.save("companion/ch09/expected/we3_enrichment.txt")


if __name__ == "__main__":
    main()
