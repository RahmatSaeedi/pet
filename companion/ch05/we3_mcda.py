"""WE 5-3 (E): weighted MCDA of the three supply options with weight
sensitivity (eq-ch05-mcda, eq-ch05-crossover).

Every option is defined at its best (Chapter 5 v4): A buys FDG from TWO
regional suppliers (common-cause beta, WE 5-2), B and C run the on-site
cyclotron with a regional backup. Must-have screening first: an option must
deliver every product of the provisional list (A-003); C-11 cannot travel
(radius 0 km, WE 5-1), so A fails unless the list drops C-11.
Two criteria are computed: reliability (patients without FDG per year,
interval scale between one regional supplier = 0 and no loss = 10) and cost
per FDG dose (WE 5-5, ratio scale). The other five are judged scores
(register, tag c).
"""
from __future__ import annotations

import numpy as np

from common import data, model
from homayoun.report import Report, write_csv
import we1_radius
import we2_reliability
import we5_lcod

NAMES = ["A", "B", "C"]
FEAS = [1, 2]                      # options that pass the screening (B, C)


def lost_patients():
    _, _, rel = we2_reliability.solve()
    lost = {r[0]: r[3] for r in rel}
    return lost


def screening():
    """C-11 delivery radius for a purchased supply at the largest overfill
    limit; on-site production needs no transport."""
    _, _, limits, rows = we1_radius.solve()
    c11 = next(x for x in rows if x[0] == "C-11")
    radius = c11[4][-1]
    return limits[-1], radius, [radius > 0.0, True, True]


def score_matrix():
    lost = lost_patients()
    ref_worst = lost["1 regional supplier"]
    rel = [lost["2 identical suppliers, CCF"],
           lost["cyclotron + regional backup"],
           lost["cyclotron + regional backup"]]
    _, lcod, _, _, _ = we5_lcod.solve()
    cost = [lcod[k] for k in NAMES]
    s_rel = model.interval_score(rel, ref_worst, 0.0)
    s_cost = model.cost_score(cost)
    rows = []
    for k, name in enumerate(NAMES):
        judged = data.reg(f"mcda.scores_{name}")
        rows.append([s_rel[k], s_cost[k]] + judged[2:])
    return np.array(rows, dtype=float), rel, cost, ref_worst


# [start: solve]
def solve():
    s, lost, cost, ref = score_matrix()
    w = np.array(data.reg("mcda.weights"))
    total = model.weighted_sum(s, w)
    crit = data.reg("mcda.criteria")
    sub = s[FEAS]                                   # B and C only
    ranges = [model.crossover_weight(sub, w, j)[1] for j in range(len(crit))]
    js = range(len(crit))
    cross_bc = [model.crossover_analytic(s, w, j, 1, 2) for j in js]
    cross_ab = [model.crossover_analytic(s, w, j, 0, 1) for j in js]
    p50 = model.dirichlet_rank1(sub, w, 50.0, 20000, 1)
    p10 = model.dirichlet_rank1(sub, w, 10.0, 20000, 1)
    pall = model.dirichlet_rank1(s, w, 50.0, 20000, 1)
    return (s, w, total, crit, ranges, p50, p10, lost, cost, cross_bc,
            cross_ab, pall)
# [end: solve]


# [start: overturn]
def overturn(s, w, j: int):
    """Turn the weight of criterion j away from its base value, the others in
    proportion, until A is no longer FIRST among all three. Returns
    (weight, who is first then) for each direction in which that happens."""
    out = []
    for end in (1.0, 0.0):
        hits = []
        for k in (1, 2):
            x = model.crossover_analytic(s, w, j, 0, k)
            if x is not None and min(w[j], end) < x < max(w[j], end) - 1e-9:
                hits.append((abs(x - w[j]), x, NAMES[k]))
        if hits:
            _, x, who = min(hits)
            out.append((x, who))
    return out
# [end: overturn]


def tie(x) -> str:
    """A tie weight inside (0, 1), or 'none' when the order never changes."""
    return "none" if x is None or not 0.0 < x < 1.0 - 1e-9 else f"{x:.3f}"


def main():
    (s, w, total, crit, ranges, p50, p10, lost, cost, cross_bc, cross_ab,
     pall) = solve()
    fmax, rad, ok = screening()
    _, _, _, ref = score_matrix()
    doses = we5_lcod.solve()[0]
    r = Report()
    r.line("Option A at its best: two regional FDG suppliers (beta 0.10)")
    r.line(f"Screen: purchased C-11 radius at F_max = {fmax:g}: {rad:.0f} km")
    r.table(["option", "lost pat./a", "cost/dose", "passes screen"],
            [[n, lost[k], cost[k], "yes" if ok[k] else "no"]
             for k, n in enumerate(NAMES)], ["s", ".1f", ".0f", "s"])
    r.kv("reliability scale: worst (1 supplier)", ref, ".1f", "patients/a")
    r.line()
    r.line("Scores 0-10 (rel. interval, cost ratio; others judged)")
    r.table(["criterion", "weight", "A", "B", "C"],
            [[c, w[j], s[0, j], s[1, j], s[2, j]] for j, c in enumerate(crit)],
            ["s", ".2f", ".1f", ".1f", ".1f"])
    r.table(["", "", "A", "B", "C"], [["weighted total", "", *total]],
            ["s", "s", ".2f", ".2f", ".2f"])
    r.line()
    r.kv("first among all three", NAMES[int(np.argmax(total))])
    r.kv("first among feasible (B, C)", NAMES[FEAS[int(np.argmax(total[FEAS]))]])
    r.kv("extra cost of keeping C-11 (B-A)", (cost[1] - cost[0]) * doses / 1e6,
         ".2f", "M/a")
    r.line()
    r.line("Weight of each criterion at which two options tie:")
    r.table(["criterion", "base", "B=C at", "B first from", "to", "A=B at"],
            [[c, w[j], tie(cross_bc[j]), rg[0], rg[1], tie(cross_ab[j])]
             for j, (c, rg) in enumerate(zip(crit, ranges))],
            ["s", ".2f", "s", ".3f", ".3f", "s"])
    r.line()
    r.line("No screen: one weight turned until A is no longer first, and who is then")
    rows = []
    for j, c in enumerate(crit):
        hit = overturn(s, w, j)
        rows.append([c, w[j], tie(model.crossover_analytic(s, w, j, 0, 2)),
                     *((f"{hit[0][0]:.3f}", hit[0][1]) if hit else ("none", "-"))])
    r.table(["criterion", "base", "A=C at", "A loses at", "to"], rows,
            ["s", ".2f", "s", "s", "s"])
    r.line()
    r.line("P(rank 1) with Dirichlet weights:")
    r.table(["option", "B,C c=50", "B,C c=10", "all c=50"],
            [["A", "-", "-", pall[0]], ["B", p50[0], p10[0], pall[1]],
             ["C", p50[1], p10[1], pall[2]]], ["s", ".3f", ".3f", ".3f"])
    r.save("companion/ch05/expected/we3_mcda.txt")
    # sweep of the product-breadth weight for the figure
    j = crit.index("product_breadth")
    rows = []
    for wj in np.linspace(0, 0.6, 61):
        t = model.total_vs_weight(s, w, j, wj)
        rows.append([wj, *t])
    write_csv("diagrams/data/ch05-mcda-sweep.csv", ["w", "A", "B", "C"], rows)


if __name__ == "__main__":
    main()
