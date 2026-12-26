"""WE 4-9 (N): numerical conditioning of the analytic Bateman solution for
nearly equal decay constants, and stiffness of a generator chain.

Part 1: the two-member factor (e^{-l1 t} - e^{-l2 t}) / (l2 - l1) for
l2 = l1 (1 + d), at t = 1 / l1, computed (i) as written, (ii) with expm1,
against a 50-digit reference (mpmath). Part 2: the same for the third
member of a chain with l = l1 (1, 1 + d, 1 + 2d): the general analytic
formula against the matrix exponential. Part 3: Sr-82 -> Rb-82 over 60 d,
explicit and implicit integrators.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np

import inputs
from inputs import model
from homayoun.report import Report, write_csv

mp.mp.dps = 50
DELTAS = [10.0 ** -k for k in range(1, 15, 2)]


def ref_two(l1, l2, t):
    l1, l2, t = mp.mpf(l1), mp.mpf(l2), mp.mpf(t)
    return (mp.e ** (-l1 * t) - mp.e ** (-l2 * t)) / (l2 - l1)


def ref_three(ls, t):
    ls = [mp.mpf(x) for x in ls]
    t = mp.mpf(t)
    s = mp.mpf(0)
    for i in range(3):
        den = mp.mpf(1)
        for j in range(3):
            if j != i:
                den *= ls[j] - ls[i]
        s += mp.e ** (-ls[i] * t) / den
    return ls[0] * ls[1] * s


# [start: solve]
def conditioning(l1=1.0, t=1.0):
    rows = []
    for d in DELTAS:
        l2 = l1 * (1.0 + d)
        ref = ref_two(l1, l2, t)
        e_naive = abs(model.two_member_naive(l1, l2, t) - ref) / ref
        e_stable = abs(model.two_member_stable(l1, l2, t) - ref) / ref
        ls = [l1, l1 * (1 + d), l1 * (1 + 2 * d)]
        r3 = ref_three(ls, t)
        e_gen = abs(model.bateman_analytic(ls, 1.0, t)[2] - r3) / r3
        m = model.chain_matrix(ls, [(0, 1, 1.0), (1, 2, 1.0)])
        e_expm = abs(model.solve_expm(m, [1.0, 0.0, 0.0], t)[2] - r3) / r3
        rows.append((d, float(e_naive), float(e_stable), float(e_gen),
                     float(e_expm)))
    return rows


def stiffness(days=60.0):
    from scipy.integrate import solve_ivp
    l1 = inputs.lam_of("Sr-82", "min")
    l2 = inputs.lam_of("Rb-82", "min")
    m = model.chain_matrix([l1, l2], [(0, 1, 1.0)])
    t_end = days * 1440.0
    h_max = model.euler_stable_step([l1, l2])
    out = {"h_max": h_max, "euler_steps": math.ceil(t_end / h_max),
           "ratio": l2 / l1}
    exact = model.solve_expm(m, [1.0 / l1, 0.0], t_end)   # A1(0) = 1
    for meth in ("RK45", "Radau", "LSODA"):
        sol = solve_ivp(lambda _, y: m @ y, (0.0, t_end), [1.0 / l1, 0.0],
                        method=meth, rtol=1e-8, atol=1e-6)
        err = abs(sol.y[1, -1] - exact[1]) / exact[1]
        out[meth] = (sol.nfev, err)
    return out
# [end: solve]


def main():
    rows = conditioning()
    st = stiffness()
    r = Report()
    r.line("Relative error at t = 1/l1, l2 = l1(1 + d) (two members) and")
    r.line("l = l1(1, 1 + d, 1 + 2d) (third member of three):")
    r.table(["d", "naive", "expm1 form", "general 3", "expm 3"],
            [[f"{d:.0e}", a, b, c, e] for d, a, b, c, e in rows],
            ["s", ".1e", ".1e", ".1e", ".1e"])
    r.line()
    r.line("Sr-82 -> Rb-82 over 60 d (time in min):")
    r.kv("stiffness ratio l2/l1", st["ratio"], ".0f")
    r.kv("largest stable explicit Euler step", st["h_max"], ".1f", "min")
    r.kv("explicit Euler steps needed", st["euler_steps"], "d")
    for meth in ("RK45", "Radau", "LSODA"):
        n, e = st[meth]
        r.kv(f"{meth}: calls, relative error", f"{n}, {e:.1e}")
    r.save("companion/ch04/expected/we9_numerics.txt")

    dense = [10.0 ** (-x / 4) for x in range(4, 61)]
    pts = []
    for d in dense:
        l2 = 1.0 + d
        ref = ref_two(1.0, l2, 1.0)
        a = abs(model.two_member_naive(1.0, l2, 1.0) - ref) / ref
        b = abs(model.two_member_stable(1.0, l2, 1.0) - ref) / ref
        ls = [1.0, 1.0 + d, 1.0 + 2 * d]
        r3 = ref_three(ls, 1.0)
        c = abs(model.bateman_analytic(ls, 1.0, 1.0)[2] - r3) / r3
        pts.append([d, max(float(a), 1e-17), max(float(b), 1e-17),
                    max(float(c), 1e-17)])
    write_csv("diagrams/data/ch04-conditioning.csv", ["d", "naive", "stable", "gen3"],
              pts)


if __name__ == "__main__":
    main()
