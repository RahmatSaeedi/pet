"""Lessons g-criteria and g-optimum: what to maximise and the optimal
irradiation length. Output: expected/l_g_opt.txt, diagrams/data/ch25-opt.csv
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

import common as c
from common import Report, m, data
from homayoun.report import write_csv
from l_c_coupled import lu_pair


# [start: solve]
def make_activity(p, b, a, lam):
    """Activity per initial target atom versus irradiation time (s)."""
    return lambda T: lam * float(m.two_step(1.0, p, b, a, T))


def tangent_root(lam, tau):
    """No burn-out, constant target:
    T* solves e^{lam T} = 1 + lam (T + tau)."""
    return m.optimum_simple_rate(lam, tau)


def best_rate(f, tau, t_hi):
    """T* maximising f(T)/(T + tau) numerically, and the value."""
    return m.optimum_rate(f, tau, t_hi)
# [end: solve]


def species():
    sc, p, b, a = lu_pair()
    lu = (p, b, a, sc["lam177"])
    cu = c.cu_scenario()
    cu_s = (cu["r63"], cu["r63"], cu["lam64"], cu["lam64"])
    te = c.te_scenario()
    i_s = (te["r130"], te["r130"], te["lam_i"] + te["burn_i"], te["lam_i"])
    mo = c.r_ng("Mo-98")
    mo_s = (mo, mo, m.lam("Mo-99"), m.lam("Mo-99"))
    return [("Lu-177", lu), ("Cu-64", cu_s), ("I-131", i_s), ("Mo-99", mo_s)]


def main():
    r = Report()
    tau = float(data.reg("ch25.delivery")["turnaround_d"]) * c.DAY
    p, b, a, lam = species()[0][1]
    f = make_activity(p, b, a, lam)
    r.line("Lu-177 direct route in the trap: three criteria")
    t_eob = m.t_max(b, a)
    r.kv("(1) maximum of A at EOB: t*", t_eob / c.DAY, ".3f", "d")
    r.kv("    activity at t* per atom", f(t_eob), ".4e", "Bq")
    r.kv("    activity at 7 d, share of max", f(7 * c.DAY) / f(t_eob), ".4f")
    tr, vr = best_rate(f, tau, 60 * c.DAY)
    r.kv("(2) max of A/(T+tau), tau = 1 d: T*", tr / c.DAY, ".3f", "d")
    r.kv("    A(T*)", f(tr), ".4e", "Bq")
    r.kv("    A(T*)/A(t*)", f(tr) / f(t_eob), ".4f")
    r.kv("    rate A/(T+tau) at T*", vr * c.DAY, ".4e", "Bq/d")
    r.kv("    rate at t*", f(t_eob) / (t_eob + tau) * c.DAY, ".4e", "Bq/d")
    r.kv("    rate at 7 d", f(7 * c.DAY) / (7 * c.DAY + tau) * c.DAY, ".4e", "Bq/d")
    # tangent condition check
    h = 1.0
    d1 = (f(tr + h) - f(tr - h)) / (2 * h)
    r.kv("    tangent check A'(T*)(T*+tau) / A(T*)", d1 * (tr + tau) / f(tr), ".5f")
    r.line()
    r.line("Optimal T* (d) for maximum A/(T+tau) versus the turnaround tau")
    rows = []
    for t_d in (0, 0.5, 1, 2, 3, 5, 7):
        row = [t_d]
        for name, (pp, bb, aa, ll) in species():
            ff = make_activity(pp, bb, aa, ll)
            tt, _ = best_rate(ff, t_d * c.DAY, 400 * c.DAY)
            row.append(tt / c.DAY)
        rows.append(row)
    r.table(["tau d"] + [n for n, _ in species()], rows,
            [".1f", ".3f", ".3f", ".3f", ".3f"])
    r.line()
    r.line("No burn-out, no target loss (closed form e^{lam T} = 1+lam(T+tau))")
    rows = []
    for name, (pp, bb, aa, ll) in species():
        rows.append([name] + [tangent_root(ll, t_d * c.DAY) / c.DAY
                              for t_d in (0.5, 1, 3)])
    r.table(["product", "tau 0.5 d", "tau 1 d", "tau 3 d"], rows,
            ["s", ".4f", ".4f", ".4f"])
    r.save("companion/ch25/expected/l_g_opt.txt")
    tt = np.linspace(0.2, 40, 160)
    fb = make_activity(p, b, a, lam)
    f0 = make_activity(p, 0.0, lam, lam)
    write_csv("diagrams/data/ch25-opt.csv", ["T_d", "A_eob", "rate_burn",
                                             "rate_plain"],
              [[t, fb(t * c.DAY) / fb(t_eob),
                fb(t * c.DAY) / (t * c.DAY + tau) / vr,
                f0(t * c.DAY) / (t * c.DAY + tau)
                / best_rate(f0, tau, 60 * c.DAY)[1]] for t in tt], ".6g")


if __name__ == "__main__":
    main()
