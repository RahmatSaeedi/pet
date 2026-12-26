"""WE 4-5 (N): a three-member chain solved numerically and compared with
the analytic Bateman solution.

Chain: Mo-99 -> Tc-99m -> Tc-99, with two branches: a fraction b of the
Mo-99 decays passes through Tc-99m (WE 4-6), the rest feeds the Tc-99
ground state directly; Tc-99m decays by IT (to Tc-99) and by a tiny beta-
branch (to Ru-99, leaves the chain). Start: a freshly eluted column (only
Mo-99). Three solvers: analytic (superposition of two linear chains),
matrix exponential, and an ODE integrator (Radau, implicit).
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import model
from homayoun.report import Report, write_csv

L1 = inputs.lam_of("Mo-99", "h")
L2 = inputs.lam_of("Tc-99m", "h")
L3 = inputs.lam_of("Tc-99", "h")
TIMES = [6.0, 24.0, 72.0, 168.0]


# [start: solve]
def analytic(t, b, f_it):
    """Atoms per initial Mo-99 atom: path 1->2->3 (fractions b, f_it) plus
    path 1->3 (fraction 1 - b), each a linear Bateman chain."""
    n_a = model.bateman_analytic([L1, L2, L3], 1.0, t, branch=[b, f_it])
    n_b = model.bateman_analytic([L1, L3], 1.0, t, branch=[1.0 - b])
    return np.array([n_a[0], n_a[1], n_a[2] + n_b[1]])


def numeric(t, b, f_it):
    m = model.chain_matrix([L1, L2, L3], [(0, 1, b), (0, 2, 1.0 - b),
                                          (1, 2, f_it)])
    by_expm = model.solve_expm(m, [1.0, 0.0, 0.0], t)
    from scipy.integrate import solve_ivp
    sol = solve_ivp(lambda _, y: m @ y, (0.0, max(np.atleast_1d(t))),
                    [1.0, 0.0, 0.0], method="Radau", t_eval=np.atleast_1d(t),
                    rtol=1e-10, atol=1e-14)
    return by_expm, sol.y, sol.nfev


def solve():
    b = inputs.b_mo_tc()
    f_it = inputs.br("Tc-99m", "IT")
    ts = np.array(TIMES)
    an = analytic(ts, b, f_it)
    ex, ode, nfev = numeric(ts, b, f_it)
    err_expm = np.max(np.abs(ex - an) / an)
    err_ode = np.max(np.abs(ode - an) / an)
    ratio = an[2] / an[1]                 # Tc-99 atoms per Tc-99m atom
    return b, f_it, ts, an, ex, err_expm, err_ode, nfev, ratio
# [end: solve]


def main():
    b, f_it, ts, an, ex, e1, e2, nfev, ratio = solve()
    r = Report()
    r.kv("b (Mo-99 decays through Tc-99m)", b, ".4f")
    r.kv("IT fraction of Tc-99m", f_it, ".6f")
    r.kv("lambda_3 (Tc-99)", L3, ".3e", "1/h")
    r.line()
    r.line("Atoms per initial Mo-99 atom (analytic):")
    r.table(["t h", "N1 Mo-99", "N2 Tc-99m", "N3 Tc-99", "N3/N2"],
            [[t, an[0][k], an[1][k], an[2][k], ratio[k]]
             for k, t in enumerate(ts)],
            [".0f", ".5f", ".5f", ".5f", ".2f"])
    r.line()
    r.kv("max relative difference, expm", e1, ".1e")
    r.kv("max relative difference, Radau", e2, ".1e")
    r.kv("right-hand-side calls, Radau", nfev, "d")
    r.kv("Tc-99m atoms / all Tc atoms, 24 h", 1 / (1 + ratio[1]), ".3f")
    r.kv("Tc-99m atoms / all Tc atoms, 72 h", 1 / (1 + ratio[2]), ".3f")
    r.save("companion/ch04/expected/we5_chain3.txt")

    t = np.linspace(0.0, 168.0, 169)
    a = analytic(t, b, f_it)
    write_csv("diagrams/data/ch04-chain3.csv", ["t", "n1", "n2", "n3"],
              [[t[k], a[0][k], a[1][k], a[2][k]] for k in range(len(t))])
    tm = np.arange(12.0, 169.0, 12.0)
    e, _, _ = numeric(tm, b, f_it)
    write_csv("diagrams/data/ch04-chain3-num.csv", ["t", "n1", "n2", "n3"],
              [[tm[k], e[0][k], e[1][k], e[2][k]] for k in range(len(tm))])


if __name__ == "__main__":
    main()
