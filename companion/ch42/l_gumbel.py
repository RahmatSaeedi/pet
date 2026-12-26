"""Lesson e-gumbel: the maximum of many values, the Gumbel law, and the return level.

Daily values are standard exponentials (mean 1). The maximum of n of them has the exact
law (1 - exp(-x))^n; the Gumbel law exp(-exp(-(x - ln n))) is its limit. Checked by
drawing 20000 simulated years of 365 daily values each.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report


# [start: gumbel]
def gumbel_cdf(x, loc, scale):
    """P[X <= x] = exp(-exp(-(x - loc)/scale))."""
    return math.exp(-math.exp(-(x - loc) / scale))


def return_level(loc, scale, T):
    """x_T with P[X > x_T] = 1/T:  loc + scale * y_T.

    y_T = -ln(-ln(1 - 1/T))."""
    return loc + scale * (-math.log(-math.log1p(-1.0 / T)))
# [end: gumbel]


def main():
    r = Report()
    r.line("exact CDF (1 - e^-x)^n against the Gumbel limit exp(-e^-(x - ln n))")
    rows = []
    for n in (10, 30, 365):
        worst, at = 0.0, 0.0
        for x in np.linspace(0.5 * math.log(n), math.log(n) + 8, 400):
            ex = (1 - math.exp(-x)) ** n
            g = gumbel_cdf(x, math.log(n), 1.0)
            if abs(ex - g) > worst:
                worst, at = abs(ex - g), x
        mean_ex = sum(1.0 / k for k in range(1, n + 1))  # E max = H_n for exponentials
        rows.append([n, worst, at - math.log(n), mean_ex, math.log(n) + m.EULER])
    r.table(["n", "max |dF|", "at x-ln n", "E[max] = H_n", "ln n + gamma"], rows,
            ["d", ".2e", ".2f", ".5f", ".5f"])
    c.publish(gum_dF_365=rows[2][1], gum_dF_10=rows[0][1], gum_dF_30=rows[1][1])
    r.line()
    rng = np.random.default_rng(4209)
    years, n = 20000, 365
    mx = np.empty(years)
    for i in range(0, years, 1000):
        mx[i:i + 1000] = rng.exponential(size=(1000, n)).max(axis=1)
    r.line(f"simulation: {years} years x {n} daily draws; empirical against Gumbel(ln n, 1)")
    rows = []
    zz = []
    for p in (0.5, 0.9, 0.98, 0.998):
        x = math.log(n) - math.log(-math.log(p))
        emp = float((mx <= x).mean())
        se = math.sqrt(emp * (1 - emp) / years) if 0 < emp < 1 else float("nan")
        rows.append([p, x, emp, se, (emp - p) / se])
        zz.append((emp - p) / se)
    r.table(["F", "x", "empirical F", "se", "diff/se"], rows, [".3f", ".3f", ".5f", ".5f", "+.2f"])
    r.line(f"mean of the simulated maxima = {mx.mean():.4f}; H_n = {sum(1 / k for k in range(1, n + 1)):.4f};"
           f" se = {mx.std(ddof=1) / math.sqrt(years):.4f}")
    r.line(f"sd of the maxima = {mx.std(ddof=1):.4f}; Gumbel pi/sqrt(6) = {math.pi / math.sqrt(6):.4f}")
    c.publish(gum_mc_z=zz, gum_mc_mean=float(mx.mean()), gum_mc_sd=float(mx.std(ddof=1)))
    r.line()
    r.line("the reduced variate y_T = -ln(-ln(1 - 1/T)) against ln T")
    rows = []
    for T in (2, 10, 50, 100, 475, 1000, 2475, 10000, 100000):
        y = m.y_of_T(T)
        rows.append([T, y, math.log(T), math.log(T) - y, 1 / (2 * T)])
    r.table(["T", "y_T", "ln T", "ln T - y_T", "1/(2T)"], rows, [".0f", ".5f", ".5f", ".2e", ".2e"])
    r.line()
    loc, sc = c.FLOOD["loc_m"], c.FLOOD["scale_m"]
    r.line(f"example: loc = {loc} m, scale = {sc} m (return level = loc + scale y_T)")
    r.table(["T [a]", "level [m]"], [[T, return_level(loc, sc, T)] for T in (2, 10, 100, 1000, 10000)],
            [".0f", ".3f"])
    r.save(c.out("l_gumbel"))


if __name__ == "__main__":
    main()
