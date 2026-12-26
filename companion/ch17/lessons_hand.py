"""Chapter 17, the small cases that the lessons do by hand: every number of
these blocks is checked here.

1. Two cells with a fixed source and a matrix that is not symmetric.
2. One fuel cell with two groups: k, importance, two sensitivities.
3. Cholesky factor of a three-input covariance matrix.
4. Adjustment of two inputs with one experiment.
Output: expected/l_hand.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun.report import Report
from lessons_bc import analytic_S, fuel_p, pair_cov


def two_cells():
    """The toy of the lesson with the return rate 2 -> 1 halved and the rest
    of the 0.25 of cell 2 absorbed."""
    A = np.array([[0.30, -0.10], [-0.20, 0.25]])
    d = np.array([0.0, 0.01])
    phi = np.linalg.solve(A, [1.0, 0.0])
    good = np.linalg.solve(A.T, d)
    wrong = np.linalg.solve(A, d)
    return phi, good, wrong


def zeta_step():
    """Symmetric toy of the lesson: relative change of R when the exchange
    rate of 0.20 grows by one per cent (all four entries move)."""
    A = np.array([[0.30, -0.20], [-0.20, 0.25]])
    d = np.array([0.0, 0.01])
    phi = np.linalg.solve(A, [1.0, 0.0])
    ad = np.linalg.solve(A.T, d)
    dA = 0.002 * np.array([[1.0, -1.0], [-1.0, 1.0]])
    return phi, ad, -float(ad @ dA @ phi) / float(d @ phi)


def one_cell_k():
    """Fuel cell with round two-group numbers (1/cm)."""
    sa1, s12, sa2, nf1, nf2 = 0.02, 0.08, 0.20, 0.02, 0.40
    A = np.array([[sa1 + s12, 0.0], [-s12, sa2]])
    F = np.array([[nf1, nf2], [0.0, 0.0]])
    phi = np.array([1.0, s12 / sa2])
    k = float((F @ phi)[0] / (A @ phi)[0])
    ad = np.array([1.0, nf2 / k / sa2])
    assert np.allclose(A.T @ ad, F.T @ ad / k)
    den = float(ad @ F @ phi)
    s_sa2 = -k * float(ad @ np.array([[0, 0], [0, sa2]]) @ phi) / den
    s_s12 = -k * float(ad @ np.array([[s12, 0], [-s12, 0]]) @ phi) / den
    return phi, k, ad, den, s_sa2, s_s12


def chol3():
    t = c.R("ch17.toy_cov")
    C = 1e4 * model.cov_from_sd_corr(t["sd"], t["corr"])
    return C, np.linalg.cholesky(C)


def one_experiment():
    """nu Sigma_f2 and Sigma_a2 of the fuel cell, measured k_inf 0.5 %
    above the calculation with 0.2 % uncertainty (per cent, per cent^2)."""
    C, s = 1e4 * pair_cov(), analytic_S(fuel_p())["nSf2"]
    S = np.array([s, -s])
    v, d = 0.2 ** 2, 0.5
    W = float(S @ C @ S) + v
    G = C @ S / W
    Cp = C - np.outer(G, S @ C)
    r0 = C[0, 1] / math.sqrt(C[0, 0] * C[1, 1])
    r1 = Cp[0, 1] / math.sqrt(Cp[0, 0] * Cp[1, 1])
    return C, S, C @ S, W, G, G * d, Cp, r0, r1, math.sqrt(S @ C @ S), \
        math.sqrt(S @ Cp @ S)


def main():
    r = Report()
    phi, good, wrong = two_cells()
    r.line("two cells, matrix not symmetric:")
    r.kv("flux", f"{phi[0]:.3f}  {phi[1]:.3f}")
    r.kv("R = 0.01 phi_2; importance of cell 1", f"{0.01 * phi[1]:.5f}  {good[0]:.5f}")
    r.kv("importance of cell 1 without the transpose", wrong[0], ".5f")
    phi, ad, dr = zeta_step()
    r.kv("symmetric case: flux; importance",
         f"{phi[0]:.3f} {phi[1]:.3f}; {ad[0]:.4f} {ad[1]:.4f}")
    r.kv("dR/R for +1 % of the exchange rate", dr, "+.5f")
    r.line()
    phi, k, ad, den, a, b = one_cell_k()
    r.line("one fuel cell, two groups:")
    r.kv("flux; importance; k", f"{phi[0]:.2f} {phi[1]:.2f}; {ad[0]:.3f} {ad[1]:.3f}; {k:.2f}")
    r.kv("importance . F . flux", den, ".2f")
    r.kv("S to Sigma_a2, to Sigma_12", f"{a:+.3f}  {b:+.3f}")
    r.line()
    C, L = chol3()
    r.line("Cholesky, three inputs (per cent^2, per cent):")
    r.table(["C1", "C2", "C3", "L1", "L2", "L3"],
            [[*C[i], *L[i]] for i in range(3)], [".2f"] * 3 + [".3f"] * 3)
    r.line()
    C, S, CS, W, G, dx, Cp, r0, r1, u0, u1 = one_experiment()
    r.line("two inputs, one experiment (per cent):")
    r.kv("C: 11, 12, 22", f"{C[0, 0]:.4f}  {C[0, 1]:.4f}  {C[1, 1]:.4f}")
    r.kv("S", f"{S[0]:+.3f}  {S[1]:+.3f}")
    r.kv("C S, S C S, W", f"{CS[0]:+.3f} {CS[1]:+.3f}  {float(S @ CS):.3f}  {W:.3f}")
    r.kv("gain", f"{G[0]:+.3f}  {G[1]:+.3f}")
    r.kv("change of the inputs (%)", f"{dx[0]:+.2f}  {dx[1]:+.2f}")
    r.kv("C after: 11, 12, 22", f"{Cp[0, 0]:.4f}  {Cp[0, 1]:.4f}  {Cp[1, 1]:.4f}")
    r.kv("sd before; after (%)", f"{math.sqrt(C[0, 0]):.2f} {math.sqrt(C[1, 1]):.2f}; "
         f"{math.sqrt(Cp[0, 0]):.2f} {math.sqrt(Cp[1, 1]):.2f}")
    r.kv("correlation before, after", f"{r0:.2f}  {r1:.2f}")
    r.kv("u of k_inf before, after (%)", f"{u0:.2f}  {u1:.2f}")
    r.save("companion/ch17/expected/l_hand.txt")


if __name__ == "__main__":
    main()
