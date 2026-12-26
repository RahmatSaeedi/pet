"""Lesson c-hick: Fitts's own 1954 table (1-oz stylus) and two straight lines.
Read in the paper: Table 1, 16 conditions, 16 persons."""
import math

import common as c
import model as m
from homayoun.report import Report

TAB = {0.25: (.392, .484, .580, .731), 0.50: (.281, .372, .469, .595),
       1.00: (.212, .260, .357, .481), 2.00: (.180, .203, .279, .388)}
AMP = (2, 4, 8, 16)


def fit(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    b = sum((a - mx) * (d - my) for a, d in zip(x, y)) / sxx
    a = my - b * mx
    ss = sum((d - a - b * e) ** 2 for e, d in zip(x, y))
    st = sum((d - my) ** 2 for d in y)
    return a, b, math.sqrt(1 - ss / st), max(abs(d - a - b * e) for e, d in zip(x, y))


r = Report()
rows = [(A, W, math.log2(2 * A / W), math.log2(A / W + 1), t) for W, ts in TAB.items() for A, t in zip(AMP, ts)]
for nm, k in (("log2(2A/W), Fitts 1954", 2), ("log2(A/W+1), used here", 3)):
    a, b, rr, mx = fit([q[k] for q in rows], [q[4] for q in rows])
    r.line(f"{nm:22s} a = {a:.3f} s, b = {b:.4f} s/bit, r = {rr:.3f}, miss {mx:.3f} s")
r.line("A in, W in, log2(2A/W), log2(A/W+1), time s")
for q in sorted(rows, key=lambda q: q[3]):
    r.line(f"{q[0]:4d} {q[1]:5.2f} {q[2]:6.2f} {q[3]:7.3f} {q[4]:7.3f}")
r.save(c.out("l_fitts"))
