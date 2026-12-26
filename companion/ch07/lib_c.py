"""Chapter 7, lessons c (balance and transport equation): pure helpers.

Uncollided transmission, angular moments of a polynomial slab angular
flux, the divergence-theorem and directional-derivative checks of the
mathematics boxes, and the storage count of a brute-force phase-space grid.
"""
from __future__ import annotations

import math


def sigma_t(n_1e24: float, sigma_s_b: float, sigma_a_b: float) -> float:
    """Macroscopic total cross section (1/cm); N in 1e24 per cm3, sigma in b."""
    return n_1e24 * (sigma_s_b + sigma_a_b)


def uncollided(s_t: float, s: float) -> float:
    """Fraction of a beam that crosses a path s (cm) without any collision."""
    return math.exp(-s_t * s)


def mu_power_integral(k: int) -> float:
    """Integral of mu^k over -1..1: 2/(k+1) for even k, 0 for odd k."""
    return 0.0 if k % 2 else 2.0 / (k + 1)


def slab_moment(coeffs, k: int) -> float:
    """Integral over mu in -1..1 of mu^k psi(mu), psi = sum c_j mu^j."""
    return sum(c * mu_power_integral(j + k) for j, c in enumerate(coeffs))


def poly_square(a: float, b: float):
    """Coefficients of (a + b mu)^2 = a^2 + 2ab mu + b^2 mu^2."""
    return [a * a, 2 * a * b, b * b]


def p1_closure_error(coeffs) -> float:
    """Relative error of the P1 guess int mu^2 psi = phi/3."""
    phi = slab_moment(coeffs, 0)
    m2 = slab_moment(coeffs, 2)
    return (phi / 3.0 - m2) / m2


def cube_divergence_check(n: int = 200):
    """J = (x^2, x y, 0) on the unit cube: volume integral of div J = 3x
    (midpoint rule in x) and the outward surface integral, both 3/2."""
    h = 1.0 / n
    vol = sum(3.0 * (i + 0.5) * h * h for i in range(n))
    surf = 1.0 + 0.5            # face x = 1 (Jx = 1) + face y = 1 (Jy = x)
    return vol, surf


def directional_check(step: float = 1e-4):
    """f = x^2 + y at (1, 0, 0), Omega = (1, 1, 0)/sqrt 2: Omega . grad f
    = 3/sqrt 2 and the difference quotient along the line."""
    o = 1.0 / math.sqrt(2.0)

    def f(x, y):
        return x * x + y
    exact = (2.0 * 1.0 + 1.0) * o
    num = (f(1.0 + step * o, step * o) - f(1.0, 0.0)) / step
    return exact, num


def phase_space_storage(n_per_dim: int, n_e: int, n_dir: int,
                        bytes_per: int = 8):
    """Number of unknowns and bytes of one time slice of psi on a grid."""
    cells = n_per_dim ** 3 * n_e * n_dir
    return cells, cells * bytes_per
