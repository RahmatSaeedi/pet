"""Lesson f-lcod: levelized cost per FDG dose against the yearly volume for
options A (buy) and B (cyclotron), the break-even volume D*
(eq-ch05-breakeven), the volume bases of the Chapter 1 mission (catchment;
plus the hospitals reachable under the total decay-factor cap; plus all
three hospitals), the annual price of option B over A on each basis, and the
expected-cost value of waiting in a two-scenario thought experiment.
"""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report, write_csv


def annual_fixed(k: str) -> float:
    r = data.reg("costs.discount_rate")
    return (data.reg("costs.capex_M")[k] * 1e6
            * model.crf(r, data.reg("costs.lifetime_a")[k])
            + data.reg("costs.fixed_opex_M")[k] * 1e6)


def annual_cost(k: str, d: float) -> float:
    return annual_fixed(k) + data.reg("costs.variable_per_dose")[k] * d


# [start: solve]
def solve():
    var = data.reg("costs.variable_per_dose")
    fa, fb = annual_fixed("A"), annual_fixed("B")
    n_star = (fb - fa) / (var["A"] - var["B"])
    base = fdg_need_per_year()
    wd = data.reg("campus.work_days")
    h = {k: data.reg(f"hospitals.h_{k}")[2] * wd for k in "abc"}
    feasible = base + h["a"] + h["b"]       # C is beyond F_max = 5 (WE 5-1)
    regional = feasible + h["c"]
    rows = []
    for n in (2000, base, 6000, feasible, regional, n_star, 15000, 20000):
        rows.append((n, fa / n + var["A"], fb / n + var["B"]))
    return fa, fb, n_star, base, feasible, regional, rows
# [end: solve]


def ramp_difference() -> float:
    """Equal annual amount (M/a) with the same present value as the
    ten-year difference B - A under the P50 demand ramp (WE 5-5 staged
    table, rows k = 0 and k = 10)."""
    import we10_staged
    _, rows, _ = we10_staged.solve()
    r = data.reg("costs.discount_rate")
    return (rows[0][1] - rows[-1][1]) / model.annuity_factor(r, 10)


def waiting(low: float, high: float):
    """Expected annual cost of three policies when the volume is low or high
    with probability 1/2 each: build B now, buy A now, wait and choose."""
    b = [annual_cost("B", d) for d in (low, high)]
    a = [annual_cost("A", d) for d in (low, high)]
    build, buy = sum(b) / 2, sum(a) / 2
    wait = sum(min(x, y) for x, y in zip(a, b)) / 2
    return build, buy, wait, (low + high) / 2


def main():
    fa, fb, n_star, base, feasible, regional, rows = solve()
    r = Report()
    r.kv("annual fixed cost A (million)", fa / 1e6, ".4f")
    r.kv("annual fixed cost B (million)", fb / 1e6, ".4f")
    r.kv("break-even volume D*", n_star, ".0f", "doses/a")
    r.kv("catchment FDG need (Ch 1)", base, ".0f", "doses/a")
    r.kv("+ hospitals A, B (reachable)", feasible, ".0f", "doses/a")
    r.kv("+ hospital C as well", regional, ".0f", "doses/a")
    r.line()
    r.table(["doses/a", "A per dose", "B per dose"], [list(x) for x in rows],
            [".0f", ".0f", ".0f"])
    r.line()
    r.line("Annual cost of B over A (million) on each volume basis")
    r.table(["basis", "doses/a", "B - A"],
            [[n, d, (annual_cost("B", d) - annual_cost("A", d)) / 1e6]
             for n, d in (("catchment", base), ("reachable net", feasible),
                          ("all hospitals", regional))],
            ["s", ".0f", ".2f"])
    r.kv("catchment with the 10-a demand ramp", ramp_difference(), ".2f",
         "M/a")
    r.line()
    build, buy, wait, mean = waiting(base, 15000.0)
    r.line(f"Thought experiment: volume {base:.0f} or 15000 (1/2 each)")
    r.table(["policy", "E[cost] M/a", "per E[dose]"],
            [["build B now", build / 1e6, build / mean],
             ["buy A now", buy / 1e6, buy / mean],
             ["wait, choose", wait / 1e6, wait / mean]],
            ["s", ".2f", ".1f"])
    r.kv("value of waiting (best now - wait)", (min(build, buy) - wait) / 1e6,
         ".2f", "M/a")
    r.save("companion/ch05/expected/lcod_curve.txt")
    var = data.reg("costs.variable_per_dose")
    pts = [[n, fa / n + var["A"], fb / n + var["B"]]
           for n in range(1500, 20001, 250)]
    write_csv("diagrams/data/ch05-lcod.csv", ["n", "a", "b"], pts)


if __name__ == "__main__":
    main()
