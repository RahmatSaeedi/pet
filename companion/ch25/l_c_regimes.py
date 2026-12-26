"""Lesson c-reading: the dimensionless solution F(tau; rho), its maximum and
the regimes for the book's routes. Output: expected/l_c_regimes.txt
"""
from __future__ import annotations

import math
import os

import numpy as np

import common as c
from common import Report, m, data


# [start: solve]
def f_dimless(tau, rho):
    """N2 / (p n0 / a) as a function of tau = a t and rho = b / a."""
    if abs(rho - 1.0) < 1e-9:
        return tau * math.exp(-tau)
    return (math.exp(-rho * tau) - math.exp(-tau)) / (1.0 - rho)


def peak(rho):
    """(tau*, F_max) of F: tau* = ln(1/rho)/(1-rho),
    F_max = rho^(rho/(1-rho))."""
    if abs(rho - 1.0) < 1e-9:
        return 1.0, math.exp(-1.0)
    return math.log(1.0 / rho) / (1.0 - rho), rho ** (rho / (1.0 - rho))
# [end: solve]


def routes():
    out = []
    lu = c.lu_direct()
    out.append(["Lu trap", lu["r176"], lu["lam177"] + lu["burn"],
                lu["lam177"]])
    luc = c.lu_direct("core")
    out.append(["Lu core", luc["r176"], luc["lam177"] + luc["burn"],
                luc["lam177"]])
    cu = c.cu_scenario()
    out.append(["Cu-64 trap", cu["r63"], cu["lam64"], cu["lam64"]])
    cu1k = cu["lam64"] + c.r_burn(1000.0)
    out.append(["Cu-64 +1000 b", cu["r63"], cu1k, cu["lam64"]])
    te = c.te_scenario()
    out.append(["I-131 trap", te["r130"], te["lam_i"] + te["burn_i"],
                te["lam_i"]])
    out.append(["Mo-99 trap", c.r_ng("Mo-98"), m.lam("Mo-99"),
                m.lam("Mo-99")])
    return out


def main():
    r = Report()
    r.line("F(tau; rho) = (exp(-rho tau) - exp(-tau)) / (1 - rho)")
    rows = []
    _, b_lu, a_lu, _ = routes()[0]
    for rho in (0.001, 0.01, 0.1, round(b_lu / a_lu, 4), 0.9, 1.0, 2.0, 10.0):
        t, f = peak(rho)
        rows.append([rho, t, f, f_dimless(1.0, rho), f_dimless(3.0, rho)])
    r.table(["rho", "tau*", "F max", "F(1)", "F(3)"], rows,
            [".4g", ".4f", ".4f", ".4f", ".4f"])
    r.line("tau* = a t*, F max = N max a / (p n0); rho = 1 is the limit")
    r.line()
    rows = []
    for name, b, a, lam in routes():
        rho = b / a
        t, f = peak(rho)
        tstar = t / a / c.DAY
        rows.append([name, b, a, rho, tstar, f, (a - lam) / lam * 100])
    r.table(["route", "b 1/s", "a 1/s", "rho", "t* d", "F max", "burn %"],
            rows, ["s", ".3e", ".3e", ".3e", ".4g", ".4f", ".3g"])
    r.line("burn % = burn-out rate as a percentage of the decay constant")
    r.save("companion/ch25/expected/l_c_regimes.txt")
    write_csv(round(b_lu / a_lu, 4))


def write_csv(rho_lu):
    """diagrams/data/ch25-regimes.csv: F(tau; rho) for four rho."""
    import numpy as np
    rhos = (0.001, 0.1, rho_lu, 2.0)
    out = ["tau," + ",".join(f"r{i}" for i in range(len(rhos)))]
    for tau in np.linspace(0.0, 6.0, 121):
        out.append(f"{tau:.3f}," + ",".join(f"{f_dimless(tau, r):.5f}" for r in rhos))
    path = os.path.join(c.HERE, "..", "..", "diagrams", "data", "ch25-regimes.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
