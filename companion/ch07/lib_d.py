"""Chapter 7, group d (P1 and Fick's law): pure helpers.

Legendre polynomials and projections, the lab mean scattering cosine by
direct integration of the elastic kinematics, the exact one-speed
infinite-medium relaxation constant (isotropic scattering) against its
diffusion value, and the angular flux of an S_N slab per direction.
Units: cm, cm^-1; slab angular flux psi(x, mu) is per unit mu
(phi = int psi dmu over [-1, 1]).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq


def awr(element: str) -> float:
    """Mass of the scattering atom over the neutron mass (the 'A' of
    mu_bar = 2/(3A)): CIAAW atomic weight / neutron mass in u (CODATA)."""
    from homayoun import data
    nu = data.nuclear()
    m_n_u = nu["constants"]["m_n_c2_MeV"]["value"] / \
        nu["constants"]["u_c2_MeV"]["value"]
    return nu["atomic_weight"][element]["value"] / m_n_u


def legendre(l: int, mu):
    """P_0 ... P_3 written out (the lesson builds them by hand)."""
    mu = np.asarray(mu, dtype=float)
    if l == 0:
        return np.ones_like(mu)
    if l == 1:
        return mu
    if l == 2:
        return 0.5 * (3.0 * mu * mu - 1.0)
    if l == 3:
        return 0.5 * (5.0 * mu ** 3 - 3.0 * mu)
    raise ValueError(l)


def overlap(l: int, m: int, n: int = 40) -> float:
    """int_{-1}^{1} P_l P_m dmu by n-point Gauss-Legendre (exact here)."""
    x, w = np.polynomial.legendre.leggauss(n)
    return float(np.sum(w * legendre(l, x) * legendre(m, x)))


def coefficient(f, l: int, n: int = 40) -> float:
    """Expansion coefficient a_l = (2l+1)/2 int f P_l dmu."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (2 * l + 1) * float(np.sum(w * f(x) * legendre(l, x)))


def cos_lab(a: float, cos_cm):
    """Lab cosine of an elastic scatter on a free nucleus of mass number A
    (neutron mass 1) for CM cosine cos_cm."""
    c = np.asarray(cos_cm, dtype=float)
    return (1.0 + a * c) / np.sqrt(a * a + 2.0 * a * c + 1.0)


def mu_bar_numeric(a: float, n: int = 200) -> float:
    """Average of cos_lab over a CM-isotropic distribution (uniform in the
    CM cosine on [-1, 1]); the closed form is 2/(3A)."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * float(np.sum(w * cos_lab(a, x)))


def kappa_exact(c: float) -> float:
    """c < 1: root of (c / 2k) ln((1 + k)/(1 - k)) = 1 (units of Sigma_t).
    Asymptotic flux e^{-k x} of an infinite one-speed medium with isotropic
    scattering, c secondaries per collision."""
    if not 0.0 < c < 1.0:
        raise ValueError(c)
    return brentq(lambda k: c / (2 * k) * math.log((1 + k) / (1 - k)) - 1.0,
                  1e-12, 1.0 - 1e-15)


def buckling_exact(c: float) -> float:
    """c > 1: root of c arctan(B)/B = 1 (units of Sigma_t): the flux
    cos(B x) of an infinite multiplying one-speed medium."""
    if c <= 1.0:
        raise ValueError(c)
    return brentq(lambda b: c * math.atan(b) / b - 1.0, 1e-9, 1e6)


def d_ratio(c: float) -> float:
    """Effective D from exact transport divided by the Fick value 1/3
    (Sigma_t = 1): |1 - c| / kappa^2 over 1/3."""
    if c < 1.0:
        k2 = kappa_exact(c) ** 2
    else:
        k2 = buckling_exact(c) ** 2
    return abs(1.0 - c) / k2 / (1.0 / 3.0)


def angular_flux(slab, q, left: str = "reflect"):
    """Cell-average angular flux psi_m(i) of an S_N slab (companion sn.Slab)
    for the isotropic emission density q (n/cm3 s). Returns (mu, psi) with
    mu sorted from -1 to 1 and psi of shape (n_dir, n_cells)."""
    n = slab.n
    rows, mus, exit_left = [], [], []
    for sign in (-1.0, 1.0):
        for k, (mu, _w) in enumerate(zip(slab.mu, slab.w)):
            tau = slab.st * slab.h / mu
            e = np.exp(-tau)
            avg_all = np.zeros(n)
            if sign < 0:
                psi, cells = 0.0, range(n - 1, -1, -1)
            else:
                psi = exit_left[k] if left == "reflect" else 0.0
                cells = range(n)
            for i in cells:
                qi = q[i] / (2.0 * slab.st[i])
                out = psi * e[i] + qi * (1.0 - e[i])
                avg_all[i] = qi + (psi - out) / tau[i]
                psi = out
            if sign < 0:
                exit_left.append(psi)
            rows.append(avg_all)
            mus.append(sign * mu)
    order = np.argsort(mus)
    return np.array(mus)[order], np.array(rows)[order]


def partial_currents_p1(phi: float, j: float):
    """P1 partial currents (J+, J-) = (phi/4 + J/2, phi/4 - J/2)."""
    return phi / 4.0 + j / 2.0, phi / 4.0 - j / 2.0
