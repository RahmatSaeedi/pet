"""Lesson e-problem: the same reliability data scored on a ratio scale and on
an interval scale (eq-ch05-ratio, eq-ch05-interval), for option A with one
supplier (a strawman) and with two suppliers (A at its best).
"""
from __future__ import annotations

from common import model
from homayoun.report import Report
import we2_reliability

CASES = ["1 regional supplier", "2 identical suppliers, CCF",
         "2 identical, independent", "cyclotron + regional backup"]
LABEL = ["A, 1 supplier", "A, 2 suppliers CCF", "A, 2 identical", "B (cyc.+backup)"]


# [start: solve]
def solve():
    _, _, rel = we2_reliability.solve()
    lost = {x[0]: x[3] for x in rel}
    x = [lost[c] for c in CASES]
    ratio = model.cost_score(x)
    interval = model.interval_score(x, lost["1 regional supplier"], 0.0)
    return x, ratio, interval
# [end: solve]


def implied_value():
    """Money per lost patient that the baseline weights imply, from the
    indifference w_rel dv_rel = w_cost dv_cost (eq-ch05-tradeoff) between
    options A and B: one reliability point = worst/10 patients per year;
    one cost point = cost difference / score difference on the A-B chord
    of the (nonlinear) ratio scale; the local slope is printed too."""
    import we5_lcod
    from common import data
    w = data.reg("mcda.weights")
    crit = data.reg("mcda.criteria")
    w_rel = w[crit.index("reliability")]
    w_cost = w[crit.index("cost_per_dose")]
    x, _, _ = solve()
    doses, lcod, *_ = we5_lcod.solve()
    per_point_rel = x[0] / 10.0                     # patients/a per point
    c_a, c_b = lcod["A"], lcod["B"]
    local = c_a / 10.0                               # slope of 10 c_A / c at c_A
    chord = (c_b - c_a) / (10.0 - 10.0 * c_a / c_b)  # money per point, A to B
    val = (w_rel / w_cost) * chord * doses / per_point_rel
    val_local = (w_rel / w_cost) * local * doses / per_point_rel
    return w_rel, w_cost, per_point_rel, local, chord, doses, val, val_local


def main():
    x, ratio, interval = solve()
    r = Report()
    r.line("Reliability criterion: patients without FDG per year")
    r.line("ratio = 10 min/x; interval = 10 (worst - x)/(worst - 0)")
    r.line()
    r.table(["case", "lost/a", "ratio", "interval"],
            [[LABEL[k], x[k], ratio[k], interval[k]] for k in range(len(x))],
            ["s", ".1f", ".2f", ".2f"])
    r.line()
    w_rel, w_cost, ppr, local, chord, doses, val, val_l = implied_value()
    r.line("Trade-off implied by the baseline weights (A to B):")
    r.kv("one reliability point", ppr, ".2f", "patients/a")
    r.kv("one cost point, chord A-B", chord, ".2f", "per dose")
    r.kv("one cost point, local slope at A", local, ".2f", "per dose")
    r.kv("w_rel / w_cost", w_rel / w_cost, ".3f")
    r.kv("FDG doses per year", doses, ".0f")
    r.kv("implied money per lost patient", val, ".0f")
    r.kv("same with the local slope", val_l, ".0f")
    r.save("companion/ch05/expected/scales.txt")


if __name__ == "__main__":
    main()
