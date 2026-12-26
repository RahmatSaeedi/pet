"""WE 25-5 (N): the best irradiation length for a reactor cycle and for a
delivery calendar. Output: expected/we5_cycle.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
from l_g_trade import state
from l_g_opt import make_activity, species
from homayoun.chapters import load


def hot_cycle_days() -> float:
    """The cycle the CDR year is counted on (D-908): DS-II's hot cycle, read
    through Chapter 18's budget function (excess reactivity left after the
    hot, xenon and experiment losses, divided by the loss rate per day)."""
    return float(load(18, "ds2_budget").hot_budget()["days"])


def main():
    r = Report()
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    cyc = hot_cycle_days()
    step = float(data.reg("hrr_cycle14.burnup_step_pct")) / 100 * 9343.0 / 1.1639 / 10.0
    r.kv("hot cycle (DS-II, Chapter 18 budget, ANL basis)", cyc, ".2f", "FPD")
    r.kv("for comparison: energy of the 5 % burnup step (Ch 14)", step, ".2f", "FPD")
    r.kv("turnaround per batch", tau, ".1f", "d")
    r.line()
    rows = []
    for n in range(1, 11):
        T = cyc / n - tau
        if T <= 0:
            break
        s = state(T)
        rows.append([n, T, s["A_del"] / 1e12, n * s["A_del"] / 1e12,
                     100 * s["burnt"], s["ratio_del"]])
    r.line("n equal batches in one cycle, 10 mg Lu at 60 %, trap, +60 h")
    r.table(["n", "T d", "A_del TBq", "cycle TBq", "Lu176 used %", "177m/177"],
            rows, [".0f", ".2f", ".3f", ".3f", ".1f", ".2e"])
    best = max(rows, key=lambda x: x[3])
    per = max(rows, key=lambda x: x[2])
    r.kv("n with the largest total per cycle", best[0], ".0f")
    r.kv("   its total", best[3], ".3f", "TBq")
    r.kv("n with the largest activity per unit", per[0], ".0f")
    r.kv("   its total per cycle", per[3], ".3f", "TBq")
    r.kv("   units needed per cycle", per[0], ".0f")
    r.kv("total at n = 1 / total at the best n", rows[0][3] / best[3], ".4f")
    r.kv("total at the best n per unit used", best[3] / best[0], ".3f", "TBq")
    r.save("companion/ch25/expected/we5_cycle.txt")
    r = Report()
    for n in (11, 12):
        s_ = state(cyc / n - tau)
        r.kv(f"cycle total at n = {n}", n * s_["A_del"] / 1e12, ".3f", "TBq")
    r.line()
    r.line("Weekly delivery calendar: T + tau = 7 d periods")
    rows = []
    for T in (4, 5, 6, 13):
        period = T + tau
        s = state(T)
        rows.append([T, period, s["A_del"] / 1e12, s["A_del"] / 1e12 / period * 7])
    r.table(["T d", "period d", "A_del TBq", "TBq per 7 d"], rows,
            [".0f", ".0f", ".3f", ".3f"])
    r.line()
    p, b, a, lam = species()[0][1]
    f = make_activity(p, b, a, lam)
    tr, vr = m.optimum_rate(f, tau * c.DAY, 60 * c.DAY)
    r.kv("free optimum of A/(T+tau): T*", tr / c.DAY, ".3f", "d")
    r.kv("A_del per 7 d at T* (period T*+tau)", state(tr / c.DAY)["A_del"] / 1e12
         / (tr / c.DAY + tau) * 7, ".3f", "TBq")
    r.save("companion/ch25/expected/we5_cycle2.txt")


if __name__ == "__main__":
    main()
