"""Lesson 12-f: the one-delayed-group model against six groups.

Two ways to collapse the six HRR families into one: the mean-life weight
1/lam = sum (b_i/b)/lam_i (right for small reactivity, long times) and the
yield weight lam = sum b_i lam_i / b (right for the early rise). Stable
periods and the exact step responses at 1, 10 and 60 s are compared with
the six-group solution.
"""
from __future__ import annotations

import math

from common import beta_eff, data, hrr, model, nu_d, nu_total
from homayoun.report import Report

TIMES = (1.0, 10.0, 60.0)


# [start: solve]
def solve():
    k6 = hrr()
    lam_life = model.one_group_lambda(k6)
    lam_yield = float((k6.b * k6.l).sum()) / k6.beta
    sets = [("six groups", k6),
            ("1 group, mean-life", model.make_set("l", [k6.beta], [lam_life], k6.Lam)),
            ("1 group, yield", model.make_set("y", [k6.beta], [lam_yield], k6.Lam))]
    rows = []
    for d in (0.1, 0.5, 0.9):
        rho = d * beta_eff()
        for name, k in sets:
            n = model.step_exact(rho, k, TIMES)
            rows.append((d, name, model.stable_period(rho, k), *n))
    return lam_life, lam_yield, rows
# [end: solve]


def precursor_count():
    """Precursors waiting per free neutron in the critical core: (effective,
    ANL groups) and the plain number (physical beta of U-235 with the measured
    mean delay)."""
    k = hrr()
    half = data.nuclear()["neutron_xs"]["fission"]["U-235"]["delayed_mean_half_life"]
    delay = half["measured"]["value"] / math.log(2)
    beta = nu_d("U-235", 1.0e-5) / nu_total("U-235")
    return (float((k.b / k.l).sum()) / k.Lam, delay, beta * delay / k.Lam)


def main():
    ll, ly, rows = solve()
    r = Report()
    r.kv("lambda, mean-life weight", ll, ".5f", "1/s")
    r.kv("lambda, yield weight", ly, ".5f", "1/s")
    r.line()
    r.table(["rho $", "model", "T s", "n(1 s)", "n(10 s)", "n(60 s)"], rows,
            [".1f", "s", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    eff, delay, count = precursor_count()
    r.kv("precursors per neutron, importance counted", eff, ".0f")
    r.kv("mean delay, measured (U-235)", delay, ".2f", "s")
    r.kv("precursors per neutron, plain number", count, ".0f")
    r.save("companion/ch12/expected/l_onegroup.txt")


if __name__ == "__main__":
    main()
