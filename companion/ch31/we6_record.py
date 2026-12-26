"""Worked example 31-6 (G): a decision record for the number of beam tubes,
built from the allocation of WE 31-4. It lists the options, the criterion,
the thresholds at which the decision flips and what would reopen it.
Output: expected/we6_record.txt
"""
from __future__ import annotations

import common as c
from common import Report
import l_d_doping as d
import l_g_alloc as g
import we4_alloc as w4


# [start: solve]
def thresholds(val, cap, p_avail):
    """Value lost by the 1st, then 2nd, tube = break-even beam weights."""
    rows = w4.best_integer({**val, "beam": 0.0}, cap, p_avail, cap["beam"])
    base = [r[3] for r in rows]
    return [base[k - 1] - base[k] for k in (1, 2)]
# [end: solve]


def main():
    a = c.reg("allocation")
    s = d.silicon()
    pos = c.position("graphite_row")
    y, val, cap, p_av, dem_n, dem_a = g.build(a, s, pos)
    rep = Report()
    rep.line("WE 31-6: decision record, number of beam tubes")
    t = thresholds(val, cap, p_av)
    rep.kv("loss of NTD+NAA value from the first tube", t[0], ".1f")
    rep.kv("loss from the second tube", t[1], ".1f")
    rep.line("criterion: total value, weights are the decision owner's")
    rep.line()
    rows = []
    for dem in (50.0, 100.0, 150.0, 200.0):
        a2 = dict(a)
        a2["ntd_demand_t_per_year"] = dem
        y2, v2, c2, p2, dn, da = g.build(a2, s, pos)
        r2 = g.solve_lp(v2, c2, p2, fixed_beam=0)
        free = p2 - c2["NAA"] - min(c2["NTD"], p2 - c2["NAA"])
        loss1 = max(0.0, (v2["NTD"] * max(0.0, 1 - max(free, 0.0)))) if free < 1 else 0.0
        rows.append([dem, c2["NTD"], max(free, 0.0), loss1])
    rep.table(["NTD t/yr", "NTD pos", "free pos", "cost first tube"], rows,
              [".0f", ".3f", ".3f", ".1f"])
    rep.line("cost of the first tube = NTD value x (1 - free positions), floor 0")
    rep.line()
    rep.line("demand at which the best number of tubes changes, beam weight %.0f" % val["beam"])
    room = 1 - val["beam"] / val["NTD"]          # free places at which a tube just pays
    t_per_pos = a["ntd_demand_t_per_year"] / cap["NTD"]
    left = p_av - cap["NAA"]
    rep.kv("t/yr per position", t_per_pos, ".3f")
    rep.kv("second tube pays below (t/yr)", (left - 1 - room) * t_per_pos, ".1f")
    rep.kv("first tube pays below (t/yr)", (left - room) * t_per_pos, ".1f")
    rep.kv("base demand (t/yr)", a["ntd_demand_t_per_year"], ".0f")
    rep.save("companion/ch31/expected/we6_record.txt")


if __name__ == "__main__":
    main()
