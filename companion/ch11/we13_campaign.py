"""WE 11-13 (E): choosing positions for a Lu-177 campaign: number of
targets, reactivity and specific activity.

For a teaching production goal (A-214, total capture rate in Lu-176) and
the standard Lu target of WE 11-3: at each position P1 ... P5 the number
of targets needed, their total worth, and the capture rate per Lu-176 atom
relative to P1 (a proxy for the specific activity reached in a fixed
irradiation time, Ch 5 and Ch 25).
"""
from __future__ import annotations

import math

from common import R, model
from homayoun.report import Report
from we7_positions import solve as positions_solve


# [start: solve]
def solve():
    goal = R("ch11.campaign_rate")
    beta = R("hrr.beta_eff")
    rows = []
    p1_rate = None
    for p, f2, a2, w_lu, w_te, rate, merit in positions_solve():
        p1_rate = p1_rate or rate
        n = math.ceil(goal / rate)
        worth = n * w_lu
        rows.append((p, n, model.pcm(worth), 100 * worth / beta,
                     rate / p1_rate))
    return goal, rows
# [end: solve]


def main():
    goal, rows = solve()
    r = Report()
    r.kv("production goal (captures in Lu-176)", goal, ".2e", "1/s")
    r.table(["pos", "targets", "total pcm", "cents", "rate per atom"],
            [list(t) for t in rows], ["s", "d", ".2f", ".2f", ".3f"])
    r.save("companion/ch11/expected/we13_campaign.txt")


if __name__ == "__main__":
    main()
