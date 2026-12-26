"""Chapter 7, group f (boundary conditions): pure helpers.

Analytic one-group results used by the lessons on interface, vacuum and
albedo conditions. Units cm, cm^-1. Tests: companion/tests/test_ch07_f.py.
"""
from __future__ import annotations

import math


def reflector_ratio(d: float, ell: float, a_ext: float | None = None) -> float:
    """J/phi at the inner face of a non-multiplying slab (diffusion
    coefficient d, diffusion length ell) whose flux vanishes at the
    extrapolated outer face a_ext (None = semi-infinite):
    (D/L) coth(a_ext/L)."""
    if a_ext is None:
        return d / ell
    return d / ell / math.tanh(a_ext / ell)


def albedo_from_ratio(gamma: float) -> float:
    """alpha = J-/J+ = (1 - 2 gamma)/(1 + 2 gamma) with P1 partial currents
    J+- = phi/4 +- J/2 and gamma = J/phi."""
    return (1.0 - 2.0 * gamma) / (1.0 + 2.0 * gamma)


def ratio_from_albedo(alpha: float) -> float:
    """Inverse of albedo_from_ratio: gamma = (1 - alpha)/(2 (1 + alpha))."""
    return (1.0 - alpha) / (2.0 * (1.0 + alpha))


def interface_flux(s: float, sa_w: float, d_w: float, ell_w: float,
                   width_w: float, gamma_r: float):
    """Water slab 0 < x < width_w with a uniform source s, symmetric at
    x = 0, next to a reflector whose inner face has J/phi = gamma_r.
    In the water phi = s/sa_w + A cosh(x/L); continuity of phi and J at the
    interface gives the interface flux phi_i and current J_i:
    phi_i = (s/sa_w) / (1 + gamma_r L coth(w/L) / D). Returns (phi_i, J_i, A)."""
    coth = 1.0 / math.tanh(width_w / ell_w)
    phi_i = (s / sa_w) / (1.0 + gamma_r * ell_w * coth / d_w)
    j_i = gamma_r * phi_i
    a = (phi_i - s / sa_w) / math.cosh(width_w / ell_w)
    return phi_i, j_i, a


def marshak_zero(d: float) -> float:
    """Distance beyond a vacuum face at which the straight line through the
    Marshak condition phi/4 + (D/2) dphi/dx = 0 reaches zero: 2 D."""
    return 2.0 * d
