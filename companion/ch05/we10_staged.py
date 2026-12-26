"""WE 5-10 (E): staged investment - buy FDG first and add the on-site cyclotron
in year k (k = 0 means option B from the start; k = 10 means never within the
ten years), with the P50 demand growth of Chapter 1 (WE 1-5).

Present cost of the ten years (capital when spent, discounted) and the
levelized cost per dose (eq-ch05-lcod-flows). The cyclotron's capital is
annualized over its life and only the years inside the horizon are charged
(the rest is value left at year 10).
"""
from __future__ import annotations

from common import data, model, load, fdg_need_per_year, all_need_per_year
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    we5 = load(1, "we5_mc")
    _, n = we5.simulate(1)
    share = fdg_need_per_year() / all_need_per_year()
    fdg = list(we5.summary(n, 0, 0)[1] * share)
    r = data.reg("costs.discount_rate")
    capex, fixed = data.reg("costs.capex_M"), data.reg("costs.fixed_opex_M")
    var = data.reg("costs.variable_per_dose")
    life = data.reg("costs.lifetime_a")
    ann_a = capex["A"] * 1e6 * model.crf(r, life["A"])
    ann_b = capex["B"] * 1e6 * model.crf(r, life["B"])
    rows = []
    for k in range(0, 11):
        costs = []
        for t, d in enumerate(fdg):
            if t < k:      # buying (option A, capital annualized)
                costs.append(ann_a + fixed["A"] * 1e6 + var["A"] * d)
            else:          # cyclotron in operation
                costs.append(ann_b + fixed["B"] * 1e6 + var["B"] * d)
        pv = model.npv(costs, r)
        rows.append((k, pv / 1e6, pv / model.npv(fdg, r)))
    best = min(rows, key=lambda x: x[1])
    return fdg, rows, best
# [end: solve]


def main():
    fdg, rows, best = solve()
    r = Report()
    r.line("Switch year k: buy FDG in years 1..k, cyclotron from year k+1")
    r.line()
    r.table(["k", "PV cost M", "cost/dose"], [list(x) for x in rows],
            ["d", ".2f", ".0f"])
    r.line()
    r.kv("cheapest switch year in 10 a", best[0], "d")
    r.kv("its cost per dose", best[2], ".0f")
    r.kv("demand in year 10", fdg[-1], ".0f", "FDG doses")
    r.save("companion/ch05/expected/we10_staged.txt")
    write_csv("diagrams/data/ch05-staged.csv", ["k", "cost"],
              [[x[0], x[2]] for x in rows])


if __name__ == "__main__":
    main()
