"""WE 27-7: a year of U-235, our count against the IAEA statement of 2010.

Mass count only.  Published (tag b): 40-50 kg of HEU per year in Mo-99 targets,
less than 5 % of its U-235 consumed, demand about 12 000 Ci per week.
"""
from __future__ import annotations

import common as c
from common import data
from homayoun.report import Report
from l_sixday import cost


# [start: solve]
def solve():
    p = data.reg("policy27.heu_use_2010")
    e = float(data.reg("ch27.heu_enrichment_pct")) / 100.0
    xs = c.ND["neutron_xs"]["nuclides"]["U-235"]
    alpha = float(xs["sigma_g"]["value"]) / float(xs["sigma_f"]["value"])
    _, _, _, p_mw, g_week = cost(p["demand_ci_week"], c.T_IRR_D, c.DELAY_H)
    fis = g_week * 52.0                                 # g fissioned per year
    used = fis * (1.0 + alpha)                          # fissioned + captured
    u5 = [k * e * 1000.0 for k in p["kg_per_year"]]     # g of U-235 per year
    return dict(alpha=alpha, g_week=g_week, fis=fis, used=used, u5=u5,
                share=[used / x for x in u5], limit=p["consumed_max"], p_mw=p_mw)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 27-7: U-235 of one year of Mo-99 (demand 12 000 six-day Ci/week)")
    r.kv("U-235 fissioned per week", s["g_week"], ".2f", "g")
    r.kv("U-235 fissioned per year", s["fis"], ".0f", "g")
    r.kv("capture-to-fission ratio (2200 m/s)", s["alpha"], ".4f")
    r.kv("U-235 used per year, fission + capture", s["used"], ".0f", "g")
    r.kv("U-235 in 40 kg of 93 % HEU", s["u5"][0] / 1e3, ".1f", "kg")
    r.kv("U-235 in 50 kg of 93 % HEU", s["u5"][1] / 1e3, ".1f", "kg")
    r.kv("used share, 50 kg", s["share"][1] * 100, ".2f", "%")
    r.kv("used share, 40 kg", s["share"][0] * 100, ".2f", "%")
    r.kv("IAEA 2010: less than", s["limit"] * 100, ".0f", "%")
    r.save("companion/ch27/expected/we7_heu.txt")


if __name__ == "__main__":
    main()
