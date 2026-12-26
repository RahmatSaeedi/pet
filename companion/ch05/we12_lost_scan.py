"""Value of a lost scan at which option B (cyclotron + backup) costs the
same as option A, FDG only: A with one regional supplier (strawman) and A
at its best (two suppliers with a common cause).

Annual cost = levelized cost x doses (WE 5-5) + V x patients lost per year
(WE 5-2). Break-even V* = (cost_B - cost_A) / (lost_A - lost_B).
"""
from __future__ import annotations

from common import fdg_need_per_year
from homayoun.report import Report
import we2_reliability
import we5_lcod


# [start: solve]
def solve():
    doses = fdg_need_per_year()
    _, lcod, _, _, _ = we5_lcod.solve()
    _, _, rel = we2_reliability.solve()
    lost = {x[0]: x[3] for x in rel}
    lost_a = lost["1 regional supplier"]
    lost_b = lost["cyclotron + regional backup"]
    cost_a, cost_b = lcod["A"] * doses, lcod["B"] * doses
    v_star = (cost_b - cost_a) / (lost_a - lost_b)
    lost_2s = lost["2 identical suppliers, CCF"]
    v_star_2s = (cost_b - cost_a) / (lost_2s - lost_b)
    return doses, cost_a, cost_b, lost_a, lost_b, v_star, lost_2s, v_star_2s
# [end: solve]


def main():
    doses, ca, cb, la, lb, v, l2, v2 = solve()
    r = Report()
    r.kv("FDG doses per year", doses, ".0f")
    r.kv("annual cost A (million)", ca / 1e6, ".2f")
    r.kv("annual cost B (million)", cb / 1e6, ".2f")
    r.kv("patients lost per year, A, 1 supplier", la, ".1f")
    r.kv("patients lost per year, B", lb, ".1f")
    r.kv("break-even value vs A, 1 supplier", v, ".0f")
    r.line()
    r.kv("A at its best (2 suppliers, CCF): lost", l2, ".1f")
    r.kv("break-even value vs A at its best", v2, ".0f")
    r.save("companion/ch05/expected/we12_lost_scan.txt")


if __name__ == "__main__":
    main()
