"""WE 14-6 (E): fuel-cycle cost per MWd with illustrative prices (A-265,
[data requiring verification], U-134).

Levelized cost of one element (model.cost_per_mwd): purchase paid one
year before loading, energy delivered evenly over the residence time,
back-end cost paid at discharge, all discounted to the loading date.
Residence time = (discharge burnup / burnup step) cycles of (cycle + outage).
"""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report
from l_burnup import energy_inputs, units_table
from l_cycle import hrr_cycle


def case(e, u, cyc, pr, bd, rate, price_mult=1.0):
    period_a = (cyc["fpd"] + cyc["outage"]) / 365.25
    res_a = bd / u["step"] * period_a
    mwd_s = model.mwd_per_element(bd, u["m235"], e["g_bal"])
    mwd_c = mwd_s * c.control_fraction()
    cs = model.cost_per_mwd(pr["element_eur"] * price_mult, pr["back_end_eur"],
                            mwd_s, res_a, rate, pr["lead_a"])
    cc = model.cost_per_mwd(pr["control_element_eur"] * price_mult,
                            pr["back_end_eur"], mwd_c, res_a, rate, pr["lead_a"])
    share = (data.reg("hrr.n_control") * c.control_fraction()
             / c.equivalent_elements())            # control share of energy
    mean = (1 - share) * cs + share * cc           # energy-weighted
    return dict(res_a=res_a, mwd_s=mwd_s, mwd_c=mwd_c, cs=cs, cc=cc, mean=mean,
                year=mean * cyc["mwd_year"])


# [start: solve]
def solve():
    e = energy_inputs()
    u = units_table(e)
    cyc = hrr_cycle(e, u)
    pr = c.reg14("prices")
    base = case(e, u, cyc, pr, 50.0, pr["rate_per_a"])
    undiscounted = case(e, u, cyc, pr, 50.0, 0.0)
    sens = []
    for label, kw in (("Bd 40 %", dict(bd=40.0, rate=pr["rate_per_a"])),
                      ("Bd 60 %", dict(bd=60.0, rate=pr["rate_per_a"])),
                      ("rate 0 %", dict(bd=50.0, rate=0.0)),
                      ("rate 10 %", dict(bd=50.0, rate=0.10)),
                      ("price -30 %", dict(bd=50.0, rate=pr["rate_per_a"],
                                           price_mult=0.7)),
                      ("price +30 %", dict(bd=50.0, rate=pr["rate_per_a"],
                                           price_mult=1.3))):
        x = case(e, u, cyc, pr, **kw)
        sens.append([label, x["mean"], x["year"] / 1e6])
    return dict(pr=pr, base=base, und=undiscounted, sens=sens, cyc=cyc)
# [end: solve]


def main():
    s = solve()
    b, p = s["base"], s["pr"]
    r = Report()
    r.line("WE 14-6: fuel-cycle cost per MWd (illustrative prices)")
    r.kv("standard / control element price", f"{p['element_eur']:.0f}, "
         f"{p['control_element_eur']:.0f}", "", "EUR")
    r.kv("back end per element", p["back_end_eur"], ".0f", "EUR")
    r.kv("discount rate, purchase lead", f"{p['rate_per_a']:.2f}, {p['lead_a']:.1f}",
         "", "1/a, a")
    r.kv("residence time (Bd 50 %)", b["res_a"], ".3f", "a")
    r.kv("energy per standard element", b["mwd_s"], ".1f", "MWd")
    r.kv("energy per control element", b["mwd_c"], ".1f", "MWd")
    r.kv("cost per MWd, standard", b["cs"], ".1f", "EUR/MWd")
    r.kv("cost per MWd, control", b["cc"], ".1f", "EUR/MWd")
    r.kv("core mean (energy-weighted)", b["mean"], ".1f", "EUR/MWd")
    r.kv("  without discounting", s["und"]["mean"], ".1f", "EUR/MWd")
    r.kv("fuel cost per year", b["year"] / 1e6, ".3f", "MEUR/a")
    i, tau = p["rate_per_a"], b["res_a"]
    af = model.annuity_factor(i, tau)              # end-of-year flows
    dlt = math.log(1 + i)                          # continuous rate
    af_c = (1 - math.exp(-dlt * tau)) / dlt        # continuous delivery
    r.kv("AF end-of-year, continuous", f"{af:.4f}, {af_c:.4f}", "")
    r.kv("core mean, continuous delivery", b["mean"] * af / af_c, ".1f",
         "EUR/MWd")
    r.line()
    r.table(["case", "EUR/MWd", "MEUR/a"], s["sens"], ["s", ".1f", ".3f"])
    r.save("companion/ch14/expected/we6_cost.txt")


if __name__ == "__main__":
    main()
