"""WE 12-11 (N): loading and unloading an irradiation target.

Two teaching worths (A-227): the 20 g TeO2 target of WE 11-3 and the trap
load dSa2 = 0.002 1/cm of WE 10-10. Each is inserted (negative worth) or
withdrawn (positive worth) linearly in 0.1, 1 or 5 s from critical at
10 MW, without feedback and without any control action: the power at the
end of the movement and at 60 s, and the stable period after withdrawal.
"""
from __future__ import annotations

import os

from common import HERE, beta_eff, data, hrr, model
from homayoun.report import Report

CH11 = os.path.join(os.path.dirname(HERE), "ch11", "expected", "we3_targets.txt")


def te_worth_dollar():
    """Te target worth in book dollars, read by name from Chapter 11's
    WE 11-3 output (row "Te", last column = cents); register fallback."""
    try:
        for line in open(CH11, encoding="utf-8"):
            f = line.split()
            if f and f[0] == "Te" and len(f) >= 8:
                return float(f[-1]) / 100.0
    except OSError:
        pass
    return float(data.reg("ch12.target_worth_dollar")[0])


def worths():
    return [te_worth_dollar(), float(data.reg("ch12.target_worth_dollar")[1])]


# [start: solve]
def solve():
    k = hrr()
    p0 = float(data.reg("hrr.power"))
    rows = []
    for w in worths():
        for sign in (1, -1):                       # insertion, withdrawal
            d = sign * w
            for T in data.reg("ch12.target_insert_s"):
                f = (lambda t, d=d, T=T: d * beta_eff() * min(1.0, t / T))
                s = model.solve(f, k, 60.0, t_eval=[T, 60.0], rtol=1e-10,
                                atol=1e-14)
                rows.append((d, T, d / T, p0 * s.n[0], p0 * s.n[1]))
        T_w = model.stable_period(-w * beta_eff(), k)
        rows.append((-w, "T", "-", "-", T_w))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("HRR at 10 MW, target moved linearly, no feedback, no control")
    r.table(["worth $", "move s", "rate $/s", "P end MW", "P 60 s MW"],
            [x for x in rows if x[1] != "T"],
            ["+.5f", ".1f", "+.4g", ".5f", ".5f"])
    r.line()
    r.line("Stable period after withdrawing each load (positive worth)")
    r.table(["rho added $", "period s"],
            [(x[0], x[4]) for x in rows if x[1] == "T"], ["+.5f", ".1f"])
    r.save("companion/ch12/expected/we11_target.txt")


if __name__ == "__main__":
    main()
