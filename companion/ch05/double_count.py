"""Lessons e-twice, e-flip and e-weights, studio DS-I: what the scores hide.

Five questions about the table of we3_mcda, none of which changes it:
  1. breadth and strategic value both reward "made at home": breadth scored
     for what reaches the PATIENT (C buys nothing B cannot buy) instead;
  2. the three burden rows carry the same scores (9, 6, 2): the same table
     with one burden row of weight 0.12 or of weight 0.32;
  3. the reliability score of B and C with the shared cause (0.51 day), and
     buying from two unlike suppliers (0.85 day);
  4. the cost scores on a scale that has a worst level (0 to 1500 a dose);
  5. the cost scores with the doses of all three hospitals.
Each case prints the three totals, who is first, and the share of 20 000 sets
of weights (Dirichlet, kappa 50) with B above C and with each option first.
"""
from __future__ import annotations

import numpy as np

from common import data, model
from homayoun.report import Report, write_csv
import lcod_curve
import we2_reliability
import we3_mcda

N, KAPPA = 20000, 50.0


def panels(s, w, seed: int = 1):
    """(share B above C, shares first of A, B, C) over N sets of weights."""
    ww = np.random.default_rng(seed).dirichlet(np.asarray(w) * KAPPA, N)
    tot = ww @ np.asarray(s).T
    first = np.bincount(tot.argmax(axis=1), minlength=3) / N
    return float(np.mean(tot[:, 1] > tot[:, 2])), first


# [start: cases]
def cases():
    s, w, _, crit, *_ = we3_mcda.solve()
    w = np.asarray(w)
    j = {c: k for k, c in enumerate(crit)}
    out = {"the table": (s, w)}

    s1 = s.copy()                                   # 1: breadth for the patient
    s1[2, j["product_breadth"]] = s[1, j["product_breadth"]]
    out["breadth for patients"] = (s1, w)

    keep = [j[c] for c in ("reliability", "cost_per_dose", "product_breadth",
                           "lifecycle_burden", "strategic")]
    one = w[keep] / w[keep].sum()                   # 2: one burden row, weight 0.12
    out["1 burden row, 0.12"] = (s[:, keep], one)
    big = w[keep].copy()
    big[3] = 0.32
    out["1 burden row, 0.32"] = (s[:, keep], big)

    ways = we2_reliability.compare()                # 3: shared causes
    worst = ways["one supplier"][2]
    both = ways["cyclotron and a supplier"][2]
    s3 = s.copy()
    s3[1:, 0] = model.interval_score([both, both], worst, 0.0)
    out["shared cause B, C"] = (s3, w)
    s4 = s3.copy()
    s4[0, 0] = model.interval_score([ways["two unlike suppliers"][2]], worst, 0.0)[0]
    out["and A unlike pair"] = (s4, w)

    d0 = lcod_curve.solve()[3]                      # 4: cost, interval 0..1500
    s6 = s.copy()
    s6[:, 1] = model.interval_score(
        [lcod_curve.annual_cost(k, d0) / d0 for k in "ABB"], 1500.0, 0.0)
    out["cost 0 to 1500"] = (s6, w)

    d = lcod_curve.solve()[5]                       # 5: all three hospitals
    s5 = s.copy()
    s5[1:, 1] = 10 * (lcod_curve.annual_cost("A", d) / lcod_curve.annual_cost("B", d))
    out[f"cost at {d:.0f} doses"] = (s5, w)
    return out
# [end: cases]


def main():
    r = Report()
    rows = []
    for name, (s, w) in cases().items():
        t = s @ w
        bc, first = panels(s, w)
        rows.append([name, *t, "ABC"[int(t.argmax())], 100 * bc, *(100 * first)])
    r.line("totals; then % of weight sets with B above C, and with each one first")
    r.table(["case", "A", "B", "C", "first", "B>C", "A 1st", "B 1st", "C 1st"],
            rows, ["s", ".2f", ".2f", ".2f", "s", ".1f", ".1f", ".2f", ".1f"])
    s, w = cases()["breadth for patients"]
    x = model.crossover_analytic(s, w, 2, 1, 2)
    r.kv("there, breadth weight with B = C", we3_mcda.tie(x))
    s, w = list(cases().values())[-1]
    r.kv("last case, breadth weight with A = C",
         we3_mcda.tie(model.crossover_analytic(s, w, 2, 0, 2)))
    ways = we2_reliability.compare()
    cyc, like, unlike, one = (ways[k][2] for k in (
        "cyclotron and a supplier", "two like suppliers", "two unlike suppliers", "one supplier"))
    extra = (lcod_curve.annual_cost("B", lcod_curve.solve()[3])
             - lcod_curve.annual_cost("A", lcod_curve.solve()[3]))
    r.line()
    r.line("Extra money of B over A per patient saved, shared causes everywhere")
    r.table(["A buys from", "patients saved", "per patient"],
            [[n, p - cyc, extra / (p - cyc)] for n, p in (
                ("one supplier", one), ("two like suppliers", like),
                ("two unlike suppliers", unlike))], ["s", ".1f", ".0f"])
    r.kv("the C-11 right, per scan at 500 / 200 scans a year",
         f"{extra / 500:.0f} / {extra / 200:.0f}")
    reserve = 15 * data.reg("campus.work_days") * data.reg("costs.variable_per_dose")["A"]
    r.kv("a reserve of 15 doses every working day, at the purchase price",
         reserve / 1e6, ".2f", "M/a")
    r.save("companion/ch05/expected/double_count.txt")
    write_csv("diagrams/data/ch05-twice.csv", ["y", "A", "B", "C"],
              [[k, *rows[i][1:4]] for k, i in enumerate((0, 1, 2))])


if __name__ == "__main__":
    main()
