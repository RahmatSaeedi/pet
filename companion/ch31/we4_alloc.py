"""Worked example 31-4 (E): allocate the seven free graphite-row positions
among NTD silicon, NAA and beam tubes; the integer answer by enumeration
(a different route from the linear programme of l_g_alloc) and the effect of
the beam weight. Output: expected/we4_alloc.txt
"""
from __future__ import annotations

import itertools

import common as c
from common import Report
import l_d_doping as d
import l_g_alloc as g


# [start: solve]
def best_integer(val, cap, p_avail, max_tubes):
    """For each tube count, fill NAA then NTD (higher value first) and report
    the total value; the beam weight is a policy input."""
    out = []
    for nb in range(int(max_tubes) + 1):
        free = p_avail - nb
        xa = min(cap["NAA"], max(free, 0.0))
        xn = min(cap["NTD"], max(free - xa, 0.0))
        v = xn * val["NTD"] + xa * val["NAA"] + nb * val["beam"]
        out.append((nb, xn, xa, v))
    return out
# [end: solve]


def main():
    a = {**c.reg("allocation"), **c.reg("examples")["we4"]}
    s = d.silicon()
    pos = c.position("graphite_row")
    y, val, cap, p_av, dem_n, dem_a = g.build(a, s, pos)
    rep = Report()
    rep.line("WE 31-4: allocation of %g free positions" % p_av)
    rep.kv("NTD positions needed", cap["NTD"], ".4f")
    rep.kv("NAA positions needed", cap["NAA"], ".4f")
    rows = [[nb, xn, xa, v] for nb, xn, xa, v in best_integer(val, cap, p_av, cap["beam"])]
    rep.table(["tubes", "NTD pos", "NAA pos", "value"], rows, ["d", ".4f", ".4f", ".1f"])
    best = max(rows, key=lambda t: t[3])
    rep.kv("best number of tubes", best[0], "d")
    lp = g.solve_lp(val, cap, p_av)
    rep.kv("LP relaxation optimum", -lp.fun, ".1f")
    rep.kv("LP shadow price of a position", -lp.ineqlin.marginals[0], ".1f")
    rep.kv("relaxation gap (base: LP optimum)", (-lp.fun - best[3]) / -lp.fun, ".5f")
    rep.line()
    rows = []
    for vb in (500.0, 1000.0, 2000.0, 3000.0, 4000.0):
        v2 = dict(val)
        v2["beam"] = vb
        opt = max(best_integer(v2, cap, p_av, cap["beam"]), key=lambda t: t[3])
        rows.append([vb, opt[0], opt[3]])
    rep.table(["beam weight", "best tubes", "value"], rows, [".1f", "d", ".1f"])
    x0 = max(best_integer({**val, "beam": 0.0}, cap, p_av, cap["beam"]), key=lambda t: t[3])[3]
    for nb, xn, xa, v in best_integer({**val, "beam": 0.0}, cap, p_av, cap["beam"]):
        rep.kv(f"value lost by silicon and analysis with {nb} tubes", x0 - v, ".1f")
    rep.line("beam weight is a policy input")
    rep.save("companion/ch31/expected/we4_alloc.txt")


if __name__ == "__main__":
    main()
