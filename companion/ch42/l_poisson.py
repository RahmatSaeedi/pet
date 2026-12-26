"""Lesson c-poisson: exceedance probability, return period, and what '10,000-year' means.

    python companion/ch42/l_poisson.py
"""
from __future__ import annotations

import math

import common as c
import model as m

Report = c.Report

LIFE = c.LIFE["life_y"]


# [start: poisson]
def p_exceed(rate, t):
    """P(at least one event in t years) = 1 - exp(-rate t).

    expm1 keeps small rate*t exact."""
    return -math.expm1(-rate * t)


def return_period_for(p, t):
    """Return period T whose exceedance probability over t years is p."""
    return -t / math.log1p(-p)
# [end: poisson]


def main():
    r = Report()
    r.line("exceedance probability P = 1 - exp(-t/T), and the naive t/T")
    rows = []
    for T in (100.0, 475.0, 2475.0, 10000.0):
        for t in (1.0, LIFE, T):
            p = p_exceed(1.0 / T, t)
            rows.append([T, t, p, t / T, (t / T - p) / p])
    r.table(["T [a]", "t [a]", "P exact", "t/T", "(t/T-P)/P"], rows,
            [".0f", ".0f", ".6f", ".6f", ".4f"])
    r.line()
    T = 10000.0
    r.line("T = 10000 a observed over exactly 10000 a (lambda t = 1):")
    for k in range(4):
        r.line(f"  P(N = {k}) = {m.p_exactly(k, 1 / T, T):.5f}")
    r.line(f"  P(N >= 1) = {p_exceed(1 / T, T):.5f}")
    r.line(f"  P(N >= 2) = {1 - m.p_exactly(0, 1 / T, T) - m.p_exactly(1, 1 / T, T):.5f}")
    r.line(f"median waiting time to the first event = T ln 2 = {T * math.log(2):.1f} a")
    r.line(f"P(first event within 0.1 T) = {p_exceed(1 / T, 0.1 * T):.5f}")
    r.line()
    r.line(f"facility life {LIFE:.0f} a: return period that gives a target P over the life")
    rows = []
    for p in (0.5, 0.1, 0.05, 0.01, 0.001):
        rows.append([p, return_period_for(p, LIFE), return_period_for(p, 1.0)])
    r.table(["P over life", "T for life [a]", "T for 1 a [a]"], rows, [".3f", ".1f", ".1f"])
    r.line()
    r.line("two independent hazards, annual rates a and b: P_life and the sum")
    a_, b_ = 1 / 2475.0, 1 / 10000.0
    pj = p_exceed(a_ + b_, LIFE)
    r.line(f"  P(either in life)       = {pj:.6f}")
    r.line(f"  P_a + P_b (naive)       = {p_exceed(a_, LIFE) + p_exceed(b_, LIFE):.6f}")
    r.line(f"  1-(1-Pa)(1-Pb)          = {1 - (1 - p_exceed(a_, LIFE)) * (1 - p_exceed(b_, LIFE)):.6f}")
    r.line()
    r.line("short name, yearly frequency, probability in one year and in sixty years")
    r.table(["T [a]", "freq [1/a]", "P in 1 a", "P in 60 a"], [[T, 1 / T, p_exceed(1 / T, 1.0), p_exceed(1 / T, LIFE)] for T in (100.0, 475.0, 1000.0, 2475.0, 1e4)],
            [".0f", ".3e", ".3e", ".3e"])
    r.line(f"100-year level: median wait {100 * math.log(2):.1f} a; two or more in 100 a with probability "
           f"{1 - m.p_exactly(0, 0.01, 100) - m.p_exactly(1, 0.01, 100):.3f}")
    c.publish(poisson_p_life_1e4=p_exceed(1e-4, LIFE), poisson_p_T_over_T=p_exceed(1e-4, 1e4),
              poisson_T_for_1pct_life=return_period_for(0.01, LIFE),
              poisson_T_for_10pct_life=return_period_for(0.10, LIFE))
    r.save(c.out("l_poisson"))


if __name__ == "__main__":
    main()
