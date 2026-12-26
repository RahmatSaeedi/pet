"""Lesson 12-g: ramp insertions from critical (no feedback, no trip).

For ramp rates of 0.01 ... 3 $/s (A-222) from critical equilibrium: the
power when the inserted reactivity reaches 0.5 $ and 1.0 $ (prompt
critical), and the PJA error at 0.5 $. A fast ramp reaches a given
reactivity with LESS power rise than a slow one, because the precursors
have no time to build up. Writes power vs inserted reactivity for the
figure (diagrams/data/ch12-ramp.csv).
"""
from __future__ import annotations

import numpy as np

from common import beta_eff, data, hrr, model
from homayoun.report import Report, write_csv

GRID = np.linspace(0.0, 1.1, 111)          # inserted reactivity, $


# [start: solve]
def solve():
    k = hrr()
    rows, curves = [], {}
    for a in data.reg("ch12.ramp_rates_dollar_s"):
        ins = model.ramp(a * beta_eff())
        t = GRID / a
        s = model.solve(ins, k, t[-1], t_eval=t, rtol=1e-10, atol=1e-14)
        n05 = float(np.interp(0.5, GRID, s.n))
        n10 = float(np.interp(1.0, GRID, s.n))
        pj = model.pja_solve(ins, k, 0.5 / a, t_eval=[0.5 / a]).n[0]
        rows.append((a, 0.5 / a, n05, pj / n05 - 1.0, n10))
        curves[a] = s.n
    return rows, curves
# [end: solve]


def main():
    rows, curves = solve()
    r = Report()
    r.line("HRR ramps from critical, no feedback: power at 0.5 $ and 1.0 $")
    r.table(["rate $/s", "t(0.5$) s", "n at 0.5 $", "PJA err", "n at 1.0 $"],
            rows, [".2f", ".4g", ".5g", ".2e", ".5g"])
    r.save("companion/ch12/expected/l_ramp.txt")
    rates = list(curves)
    write_csv("diagrams/data/ch12-ramp.csv",
              ["rho"] + [f"r{i}" for i in range(len(rates))],
              [[GRID[j]] + [curves[a][j] for a in rates] for j in range(len(GRID))])


if __name__ == "__main__":
    main()
