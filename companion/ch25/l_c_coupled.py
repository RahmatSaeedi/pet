"""Lesson c-coupled and c-reading: the coupled target/product equations with
burn-out for the Lu-176 -> Lu-177 route in the trap: analytic solution, matrix
check, time and size of the maximum, regimes. Output: expected/l_c_coupled.txt
and diagrams/data/ch25-burnout.csv
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m, data
from homayoun.report import write_csv


# [start: solve]
def lu_pair():
    """p, b, a of the pure two-step Lu-176 -> Lu-177 chain (1/s)."""
    sc = c.lu_direct()
    p = sc["r176"] * (1.0 - sc["bm"])        # production of Lu-177
    b = sc["r176"]                           # removal of the target
    a = sc["lam177"] + sc["burn"]            # decay + burn-out of the product
    return sc, p, b, a


def closed_max(p, b, a):
    """N_max / n0 = (p/a) rho^(rho/(1-rho)), rho = b/a,
    at t* = ln(1/rho)/(a-b)."""
    rho = b / a
    return (p / a) * rho ** (rho / (1.0 - rho))
# [end: solve]


def main():
    sc, p, b, a = lu_pair()
    lam = sc["lam177"]
    r = Report()
    r.line("Lu-176 -> Lu-177 in the trap, per Lu-176 atom (two-step model)")
    r.kv("p  production rate of Lu-177", p, ".4e", "1/s")
    r.kv("b  removal rate of the target", b, ".4e", "1/s")
    r.kv("lambda of Lu-177", lam, ".4e", "1/s")
    r.kv("sigma_burn phi_th of Lu-177", sc["burn"], ".4e", "1/s")
    r.kv("a = lambda + burn-out", a, ".4e", "1/s")
    r.kv("rho = b / a", b / a, ".4f")
    r.kv("burn-out / lambda", sc["burn"] / lam, ".4f")
    r.line()
    net = m.Network(["T", "P"], [0.0, lam], [b, sc["burn"]],
                    {(0, 1): p}, {})
    days = [1, 2, 3, 5, 7, 10, 14, 21, 28]
    rows, err = [], 0.0
    for d in days:
        t = d * c.DAY
        an = float(m.two_step(1.0, p, b, a, t))
        nu = net.advance([1.0, 0.0], t, True)[1]
        sim = float(m.simple_growth(p, 1.0, lam, t))
        err = max(err, abs(an - nu) / an)
        tgt = float(m.two_step(1.0, p, b, lam, t))        # target burn-up only
        prd = p * (1 - math.exp(-a * t)) / a      # product burn-out only
        rows.append([d, an, nu, sim, tgt, prd])
    r.table(["t d", "both", "matrix", "Ch 3", "target only", "product only"],
            rows, [".0f", ".5f", ".5f", ".5f", ".5f", ".5f"])
    r.line("both = this chapter; Ch 3 = constant target, no burn-out;")
    r.line("target only: b kept, a = lambda; product only: b = 0, a kept")
    r.kv("max relative difference analytic / matrix", err, ".1e")
    r.line("(same p, b, a in both columns: a consistency check only)")
    r.save("companion/ch25/expected/l_c_coupled.txt")
    r = Report()
    tm = m.t_max(b, a)
    r.kv("t* = ln(a/b)/(a-b)", tm / c.DAY, ".3f", "d")
    r.kv("N(t*) from the two-step formula", m.n_max(1.0, p, b, a), ".5f")
    r.kv("N(t*) from (p/a) rho^(rho/(1-rho))", closed_max(p, b, a), ".5f")
    r.kv("saturation level p/a (target constant)", p / a, ".5f")
    r.kv("level without burn-out p/lambda", p / lam, ".5f")
    r.kv("N(7 d) / N(t*)", float(m.two_step(1.0, p, b, a, 7 * c.DAY))
         / closed_max(p, b, a), ".4f")
    r.save("companion/ch25/expected/l_c_coupled2.txt")
    tt = np.linspace(0.0, 28.0, 113)
    write_csv("diagrams/data/ch25-burnout.csv",
              ["t_d", "burnout", "no_burnout", "target", "target_only",
               "product_only"],
              [[t, float(m.two_step(1.0, p, b, a, t * c.DAY)),
                float(m.simple_growth(p, 1.0, lam, t * c.DAY)),
                math.exp(-b * t * c.DAY),
                float(m.two_step(1.0, p, b, lam, t * c.DAY)),
                float(m.two_step(1.0, p, 0.0, a, t * c.DAY))] for t in tt])


if __name__ == "__main__":
    main()
