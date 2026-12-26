"""WE 5-5 (E): early levelized-cost screen per FDG dose (links to Ch 69).

Option A buys FDG; B produces it with an on-site cyclotron; C adds a research
reactor whose cost is NOT charged to FDG (reactor_share_for_pet = 0): the
reactor must be paid by therapy products and multipurpose use. The program
therefore also prints the reactor's annual cost and what it would mean per
Lu-177 therapy dose if therapy alone carried it (therapy doses: Chapter 1
prostate + NET need, one therapy course of four doses per treated patient
assumed - teaching values costs.therapy_share, costs.doses_per_course).
"""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report


# [start: solve]
def solve():
    doses = fdg_need_per_year()
    r = data.reg("costs.discount_rate")
    life, capex = data.reg("costs.lifetime_a"), data.reg("costs.capex_M")
    fixed = data.reg("costs.fixed_opex_M")
    var = data.reg("costs.variable_per_dose")
    lcod = {}
    for k in ("A", "B"):
        lcod[k] = model.levelized_cost(capex[k] * 1e6, fixed[k] * 1e6, var[k],
                                       doses, r, life[k])
    reactor_annual = (capex["C"] * 1e6 * model.crf(r, life["C"])
                      + fixed["C"] * 1e6)
    share = data.reg("costs.reactor_share_for_pet")
    lcod["C"] = lcod["B"] + share * reactor_annual / doses
    epi = data.register()["epi"]
    P = data.reg("campus.catchment_population")
    patients = sum(P / 1e5 * epi[k]["value"][0] * epi[k]["value"][1]
                   for k in ("prostate", "net"))
    therapy_doses = (patients * data.reg("costs.therapy_share")
                     * data.reg("costs.doses_per_course"))
    # break-even FDG volume between A and B
    a_fix = capex["A"] * 1e6 * model.crf(r, life["A"]) + fixed["A"] * 1e6
    b_fix = capex["B"] * 1e6 * model.crf(r, life["B"]) + fixed["B"] * 1e6
    breakeven = (b_fix - a_fix) / (var["A"] - var["B"])
    return doses, lcod, reactor_annual, therapy_doses, breakeven
# [end: solve]


def screen(rate, capex_b_mult=1.0, var_a=None, doses=None):
    """A and B cost per dose and break-even for one changed input."""
    doses = doses or fdg_need_per_year()
    life, capex = data.reg("costs.lifetime_a"), data.reg("costs.capex_M")
    fixed = data.reg("costs.fixed_opex_M")
    var = dict(data.reg("costs.variable_per_dose"))
    if var_a is not None:
        var["A"] = var_a
    fa = capex["A"] * 1e6 * model.crf(rate, life["A"]) + fixed["A"] * 1e6
    fb = (capex["B"] * capex_b_mult * 1e6 * model.crf(rate, life["B"])
          + fixed["B"] * 1e6)
    return (fa / doses + var["A"], fb / doses + var["B"],
            (fb - fa) / (var["A"] - var["B"]))


def sensitivity():
    r0 = data.reg("costs.discount_rate")
    cases = [("base", screen(r0)), ("rate 0.04", screen(0.04)),
             ("rate 0.12", screen(0.12)), ("capex B x0.7", screen(r0, 0.7)),
             ("capex B x1.3", screen(r0, 1.3)),
             ("purchase 250/dose", screen(r0, var_a=250.0)),
             ("purchase 400/dose", screen(r0, var_a=400.0))]
    return cases


def main():
    doses, lcod, reactor_annual, therapy_doses, breakeven = solve()
    r = Report()
    r.line(f"FDG doses per year (Ch 1 need): {doses:.0f}; currency units")
    r.line()
    r.table(["option", "cost per FDG dose"], [[k, v] for k, v in lcod.items()],
            ["s", ".0f"])
    r.line()
    r.kv("A/B break-even FDG doses per year", breakeven, ".0f")
    r.kv("reactor annual cost (C), million", reactor_annual / 1e6, ".1f")
    r.kv("therapy doses per year (teaching)", therapy_doses, ".0f")
    r.kv("reactor cost per therapy dose", reactor_annual / therapy_doses, ".0f")
    r.line()
    r.line("One input changed at a time:")
    r.table(["case", "A/dose", "B/dose", "break-even"],
            [[n, *v] for n, v in sensitivity()], ["s", ".0f", ".0f", ".0f"])
    r.save("companion/ch05/expected/we5_lcod.txt")


if __name__ == "__main__":
    main()
