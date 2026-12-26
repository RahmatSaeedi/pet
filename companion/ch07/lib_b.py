"""Chapter 7, lessons b (density, direction, current): pure helpers.

Directions use the polar axis along x: Omega = (mu, sqrt(1-mu^2) cos w,
sqrt(1-mu^2) sin w), mu = cos(theta), azimuth w. Angular integrals are done
with the midpoint rule on a (mu, w) grid, d Omega = d mu d w.
"""
from __future__ import annotations

import math

import numpy as np


def direction(mu: float, w: float):
    """Unit vector (x, y, z) for direction cosine mu and azimuth w."""
    s = math.sqrt(max(0.0, 1.0 - mu * mu))
    return (mu, s * math.cos(w), s * math.sin(w))


def angular_integral(f, n_mu: int = 400, n_w: int = 64,
                     mu_lo: float = -1.0, mu_hi: float = 1.0) -> float:
    """Integral of f(mu, w) d Omega over mu in [mu_lo, mu_hi], w in [0, 2 pi)
    by the midpoint rule (d Omega = d mu d w)."""
    hm = (mu_hi - mu_lo) / n_mu
    hw = 2.0 * math.pi / n_w
    mu = mu_lo + hm * (np.arange(n_mu) + 0.5)
    w = hw * (np.arange(n_w) + 0.5)
    m, ww = np.meshgrid(mu, w, indexing="ij")
    return float(np.sum(f(m, ww)) * hm * hw)


def cone_fraction(theta0_deg: float) -> float:
    """Fraction of ISOTROPIC directions inside a cone of half-angle theta0
    about one axis: (1 - cos theta0)/2."""
    return 0.5 * (1.0 - math.cos(math.radians(theta0_deg)))


def crossing_cone_fraction(theta0_deg: float) -> float:
    """Fraction of the partial current J+ of an isotropic flux carried by
    directions within theta0 of the surface normal: 1 - cos^2 = sin^2."""
    return math.sin(math.radians(theta0_deg)) ** 2


def partial_currents(psi, n_mu: int = 2000, n_w: int = 16):
    """(J+, J-) of an angular flux psi(mu, w) through a plane x = const:
    J+ = int_{mu>0} mu psi dOmega, J- = int_{mu<0} |mu| psi dOmega."""
    jp = angular_integral(lambda m, w: m * psi(m, w), n_mu, n_w, 0.0, 1.0)
    jm = angular_integral(lambda m, w: -m * psi(m, w), n_mu, n_w, -1.0, 0.0)
    return jp, jm


def linear_psi(phi: float, eps: float):
    """Angular flux (phi/4 pi)(1 + eps mu): isotropic plus a small forward
    excess. Exact: J+- = (phi/4)(1 +- 2 eps/3), J = eps phi/3."""
    return lambda m, w: phi / (4.0 * math.pi) * (1.0 + eps * m) + 0.0 * w
