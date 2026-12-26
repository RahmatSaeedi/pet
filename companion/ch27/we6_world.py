"""WE 27-6 (E): the whole world's weekly demand in fission terms."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_sixday import cost


# [start: solve]
def solve():
    rows = []
    for t_d in (3.0, 5.0, 7.0):
        for dl in (0.0, c.DELAY_H, 24.0):
            a_eop, a_eob, f, p, g = cost(c.DEMAND_WEEK, t_d, dl)
            rows.append((t_d, dl, a_eob, f, p, g))
    # relation to a 10 MW reactor
    p_core = float(data.reg("hrr.power"))
    return rows, p_core
# [end: solve]


def main():
    rows, p_core = solve()
    r = Report()
    r.line("WE 27-6: world demand, 10 000 six-day Ci per week, ideal recovery")
    r.table(["T d", "delay h", "EOB Ci", "F 1/s", "P MW", "U-235 g"],
            [list(x) for x in rows], [".0f", ".0f", ".0f", ".3e", ".3f", ".2f"])
    r.line("P = fission power in the targets during their irradiation;")
    r.line("U-235 = fissioned in one weekly batch of that irradiation length")
    r.line()
    mid = [x for x in rows if x[0] == 5.0 and x[1] == c.DELAY_H][0]
    r.kv("reference case: P (T 5 d, delay 12 h)", mid[4], ".3f", "MW")
    r.kv("reactor power (HRR benchmark)", p_core, ".0f", "MW")
    r.kv("P as a share of HRR power", 100 * mid[4] / p_core, ".1f", "%")
    r.kv("energy of one batch", mid[4] * 5.0, ".2f", "MWd")
    r.kv("U-235 fissioned per MWd (Ch 14 basis)", 1.0454, ".4f", "g")
    r.kv("check: batch energy x 1.0454", mid[4] * 5.0 * 1.0454, ".2f", "g")
    r.save("companion/ch27/expected/we6_world.txt")


if __name__ == "__main__":
    main()
