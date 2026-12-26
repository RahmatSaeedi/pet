"""Chapter 7, lessons i (numerics): small pure helpers for the hand
calculations of the finite-volume scheme and of power iteration.

Everything here repeats, step by step and for a few cells, what model.py
does for many cells, so the printed intermediate numbers can be checked
with pencil and paper. Units: cm, cm^-1, s.
"""
from __future__ import annotations

import math


def face_coupling(d_left: float, h_left: float, d_right: float,
                  h_right: float) -> float:
    """Coupling D~ of the face between two cells (cm^-1): the harmonic form
    2 D_i D_j / (D_i h_j + D_j h_i) from continuity of flux and current."""
    return 2.0 * d_left * d_right / (d_left * h_right + d_right * h_left)


def boundary_coupling(d: float, h: float, gamma: float | None) -> float:
    """Leakage coefficient of a boundary half cell, J = c phi_cell.
    gamma = J/phi on the surface (1/2 Marshak); None means phi = 0."""
    if gamma is None:
        return 2.0 * d / h
    if gamma == 0.0:
        return 0.0
    return 1.0 / (h / (2.0 * d) + 1.0 / gamma)


def thomas_steps(lo, di, up, rhs):
    """Thomas algorithm, returning the forward-sweep numbers too:
    (c', d', x) with c'_i = up_i / den_i, d'_i = (rhs_i - lo_i d'_{i-1})/den_i
    and den_i = di_i - lo_i c'_{i-1}."""
    n = len(di)
    cp, dp = [0.0] * n, [0.0] * n
    for i in range(n):
        den = di[i] - (lo[i] * cp[i - 1] if i > 0 else 0.0)
        cp[i] = up[i] / den if i < n - 1 else 0.0
        dp[i] = (rhs[i] - (lo[i] * dp[i - 1] if i > 0 else 0.0)) / den
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return cp, dp, x


def eig2_k(a, f):
    """Both eigenvalues k of A phi = (1/k) F phi for a 2x2 A and diagonal
    F = (f1, f2): with x = 1/k, f1 f2 x^2 - (a11 f2 + a22 f1) x + det A = 0.
    Returns (k1, k2) with k1 > k2."""
    (a11, a12), (a21, a22) = a
    f1, f2 = f
    qa = f1 * f2
    qb = -(a11 * f2 + a22 * f1)
    qc = a11 * a22 - a12 * a21
    disc = math.sqrt(qb * qb - 4.0 * qa * qc)
    x_small = (-qb - disc) / (2.0 * qa)
    x_large = (-qb + disc) / (2.0 * qa)
    return 1.0 / x_small, 1.0 / x_large


def solve2(a, b):
    """Solve a 2x2 linear system by Cramer's rule."""
    (a11, a12), (a21, a22) = a
    det = a11 * a22 - a12 * a21
    return [(b[0] * a22 - a12 * b[1]) / det, (a11 * b[1] - a21 * b[0]) / det]


def power_steps2(a, f, s0, n_it):
    """Power iteration on a 2x2 problem, written out: solve A phi = s,
    new source F phi, k = sum(new)/sum(old), normalize to sum 1.
    Returns a list of (k, s1, s2, phi1, phi2) per iteration."""
    total = s0[0] + s0[1]
    s = [s0[0] / total, s0[1] / total]
    out = []
    for _ in range(n_it):
        phi = solve2(a, s)
        new = [f[0] * phi[0], f[1] * phi[1]]
        k = (new[0] + new[1]) / (s[0] + s[1])
        s = [new[0] / (new[0] + new[1]), new[1] / (new[0] + new[1])]
        out.append((k, s[0], s[1], phi[0], phi[1]))
    return out


def wielandt_ratio(k1: float, k2: float, ks: float | None) -> float:
    """Convergence ratio of power iteration with a Wielandt shift k_s:
    (1/k1 - 1/ks)/(1/k2 - 1/ks); without a shift it is k2/k1."""
    mu = 0.0 if ks is None else 1.0 / ks
    return (1.0 / k1 - mu) / (1.0 / k2 - mu)


def observed_order(e_coarse: float, e_fine: float, ratio: float = 2.0) -> float:
    """Order p from the errors of two meshes whose steps differ by `ratio`."""
    return math.log(e_coarse / e_fine) / math.log(ratio)
