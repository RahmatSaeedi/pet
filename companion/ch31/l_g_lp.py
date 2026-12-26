"""Lesson g-dual: the small teaching linear programme, solved by hand in the
lesson and here by listing the corners of the feasible region.

Two users share the hours of ONE place and the working hours of the people in
one invented week (register ch31.lp_teaching, tag c). Output:
expected/l_g_lp.txt and diagrams/data/ch31-lp.csv (corners of the region).
"""
from __future__ import annotations

import os

from scipy.optimize import linprog

import common as c
from common import ROOT, Report, m


def problem():
    r = c.reg("lp_teaching")
    (p1, h1, v1), (p2, h2, v2) = r["silicon"], r["analysis"]
    return [v1, v2], [[p1, p2], [h1, h2]], [r["place_hours"], r["people_hours"]]


# [start: corners]
def corners(rows, b):
    """All corners of {rows x <= b, x >= 0}: every pair of edges that meet in the region."""
    a = [list(r) for r in rows] + [[-1.0, 0.0], [0.0, -1.0]]
    bb = list(b) + [0.0, 0.0]
    out = []
    for i in range(len(a)):
        for j in range(i):
            det = a[i][0] * a[j][1] - a[i][1] * a[j][0]
            if abs(det) < 1e-12:
                continue
            x = (bb[i] * a[j][1] - a[i][1] * bb[j]) / det
            y = (a[i][0] * bb[j] - bb[i] * a[j][0]) / det
            if all(p * x + q * y <= r + 1e-9 for (p, q), r in zip(a, bb)):
                out.append((x + 0.0, y + 0.0))
    return out
# [end: corners]


def main():
    val, rows, b = problem()
    rep = Report()
    rep.line("Teaching LP: silicon batches x, analysis batches y")
    cs = sorted(set(corners(rows, b)))
    rep.table(["x", "y", "value"], [[x, y, val[0] * x + val[1] * y] for x, y in cs],
              [".1f", ".1f", ".1f"])
    best = max(cs, key=lambda t: val[0] * t[0] + val[1] * t[1])
    v0 = val[0] * best[0] + val[1] * best[1]
    rep.kv("best corner x", best[0], ".1f")
    rep.kv("best corner y", best[1], ".1f")
    rep.kv("best value", v0, ".1f")
    for k_, nm in ((0, "place"), (1, "people")):
        b2 = list(b)
        b2[k_] += 1.0
        v = max(val[0] * x + val[1] * y for x, y in corners(rows, b2))
        rep.kv(f"one more {nm} hour: new value", v, ".3f")
    res = linprog([-v for v in val], A_ub=rows, b_ub=b, method="highs")
    rep.kv("HiGHS dual of the place row", -res.ineqlin.marginals[0], ".3f")
    rep.kv("HiGHS dual of the people row", -res.ineqlin.marginals[1], ".3f")
    rep.line("place hours against value (people hours fixed)")
    tb = []
    for p in (0.0, 12.0, 24.0, 36.0, 48.0, 60.0, 72.0, 84.0, 96.0, 108.0):
        v = max(val[0] * x + val[1] * y for x, y in corners(rows, [p, b[1]]))
        tb.append([p, v])
    rep.table(["place h", "value"], tb, [".0f", ".1f"])
    with open(os.path.join(ROOT, "diagrams", "data", "ch31-lp-value.csv"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("p,v\n" + "".join(f"{p:g},{v:g}\n" for p, v in tb))
    rep.save("companion/ch31/expected/l_g_lp.txt")


if __name__ == "__main__":
    main()
