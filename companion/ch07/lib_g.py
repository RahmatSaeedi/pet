"""Chapter 7, lessons g (bare reactors): pure helpers.

Bessel J0 and J1 from their power series (the way the lesson builds them),
the first zero of J0 by bisection, slab-mode multiplication factors and
decay constants, and the sphere centre limit. Tests:
companion/tests/test_ch07_g.py (hand-checked).
"""
from __future__ import annotations

import math


def j0_coeff(k: int) -> float:
    """Coefficient a_k of x^(2k) in J0: a_k = -a_(k-1)/(4 k^2), a_0 = 1,
    i.e. (-1)^k / (4^k (k!)^2)."""
    a = 1.0
    for j in range(1, k + 1):
        a = -a / (4.0 * j * j)
    return a


def j0_series(x: float, nterms: int = 30) -> float:
    """Partial sum of J0(x) = sum_k (-1)^k (x/2)^(2k) / (k!)^2 (nterms terms)."""
    total, term = 0.0, 1.0
    for k in range(nterms):
        if k > 0:
            term *= -(x * x) / (4.0 * k * k)
        total += term
    return total


def j1_series(x: float, nterms: int = 30) -> float:
    """J1 = -J0' : sum_k (-1)^k (x/2)^(2k+1) / (k! (k+1)!)."""
    total, term = 0.0, x / 2.0
    for k in range(nterms):
        if k > 0:
            term *= -(x * x) / (4.0 * k * (k + 1))
        total += term
    return total


def bisect(f, a: float, b: float, tol: float = 1e-12, max_it: int = 200):
    """Root of f in [a, b] (f(a) f(b) < 0) by bisection; returns (root, steps)."""
    fa = f(a)
    if fa * f(b) > 0:
        raise ValueError("no sign change")
    n = 0
    while b - a > tol and n < max_it:
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        n += 1
    return 0.5 * (a + b), n


def j0_first_zero(nterms: int = 30) -> float:
    return bisect(lambda x: j0_series(x, nterms), 2.0, 3.0)[0]


def int_x_j0(x: float, n: int = 2000) -> float:
    """Integral of t J0(t) from 0 to x by Simpson's rule (n even)."""
    h = x / n
    s = 0.0
    for i in range(n + 1):
        t = i * h
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * t * j0_series(t)
    return s * h / 3.0


def slab_mode_k(kinf: float, l2: float, a_ext: float, n: int) -> float:
    """k_n = k_inf / (1 + L^2 (n pi / a_ext)^2)."""
    return kinf / (1.0 + l2 * (n * math.pi / a_ext) ** 2)


def mode_rate(v: float, d: float, sa: float, nusf: float, a_ext: float,
              n: int) -> float:
    """Growth constant omega_n (1/s) of slab mode n without delayed
    neutrons: v (nu Sigma_f - Sigma_a - D B_n^2)."""
    return v * (nusf - sa - d * (n * math.pi / a_ext) ** 2)


def sphere_shape(r: float, b: float) -> float:
    """sin(B r)/r, with its limit B at r = 0."""
    return b if r == 0 else math.sin(b * r) / r
