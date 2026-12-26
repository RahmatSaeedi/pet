"""Chapter 7, group j (transport reference and limits of diffusion): pure
helpers. One-speed, isotropic scattering, lengths in mean free paths
(Sigma_t = 1). Tests: companion/tests/test_ch07_j.py.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

MILNE = 0.7104460895     # same constant as model.MILNE


def gauss_two_point():
    """Two-point Gauss-Legendre rule on [-1, 1]: nodes +-1/sqrt(3), weights 1."""
    a = 1.0 / math.sqrt(3.0)
    return np.array([-a, a]), np.array([1.0, 1.0])


def rule_error(nodes, weights, power: int) -> float:
    """Quadrature of mu**power on [-1, 1] minus the exact integral."""
    exact = 0.0 if power % 2 else 2.0 / (power + 1)
    return float(np.sum(weights * nodes ** power) - exact)


def s2_milne(mu: float) -> float:
    """Extrapolation coefficient z0 of a pure scatterer with the two
    directions +-mu (weights 1): phi' = -J/mu^2 and phi = J/mu at the face,
    so the straight line reaches zero mu mean free paths beyond the face."""
    return mu


def transport_buckling(c: float) -> float:
    """Exact one-speed buckling (1/mfp) of an infinite multiplying medium
    with isotropic scattering: the root of c arctan(B)/B = 1 (c > 1).
    Diffusion gives B^2 = 3 (c - 1), the small-B limit of the same law."""
    return brentq(lambda b: c * math.atan(b) / b - 1.0, 1e-9, 1e6)


def transport_kappa(c: float) -> float:
    """Exact one-speed relaxation constant (1/mfp) of a non-multiplying
    medium with c = Sigma_s/Sigma_t < 1 (isotropic scattering): the root
    of (c/(2 kappa)) ln((1 + kappa)/(1 - kappa)) = 1, 0 < kappa < 1.
    Diffusion gives kappa^2 = 3 (1 - c)."""
    # same law written as kappa = tanh(kappa/c), safe when kappa -> 1
    if math.tanh(1.0 / c) == 1.0:
        return 1.0
    return brentq(lambda k: math.tanh(k / c) - k, 1e-9, 1.0, xtol=1e-14)


def diffusion_half_thickness(c: float, z0: float = MILNE) -> float:
    """Critical half-thickness (mfp) of a bare one-speed slab with c
    secondaries per collision by diffusion: D = 1/3, B^2 = 3 (c - 1),
    half of pi/B minus the extrapolation distance z0 (mfp)."""
    b = math.sqrt(3.0 * (c - 1.0))
    return math.pi / (2.0 * b) - z0


def transport_half_thickness(c: float, sn, cells: int = 200,
                             angles: int = 16) -> float:
    """Critical half-thickness (mfp) by S_N: the half-width at which k = 1
    for a slab with Sigma_t = 1, no scattering and nu Sigma_f = c (the
    critical size depends on c only). sn is the chapter's sn module."""
    def k_minus_1(half):
        mat = {"st": 1.0, "ss": 0.0, "nusf": c}
        sl = sn.Slab([(half, cells, mat)], angles)
        return sl.k_eigen("reflect", tol=1e-10)[0] - 1.0
    guess = max(diffusion_half_thickness(c), 0.05)
    lo, hi = 0.3 * guess, 3.0 * guess + 1.0
    return brentq(k_minus_1, lo, hi, xtol=1e-7)
