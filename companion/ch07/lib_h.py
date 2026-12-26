"""Chapter 7, lessons h (critical condition, flux shape, modified one-group):
pure helpers. Units cm, cm^-2. Tests: companion/tests/test_ch07_h.py."""
from __future__ import annotations

import math

from scipy.special import j1

J0_ZERO = 2.404825557695773      # first zero of J0 (same as model.J0_ZERO)


def critical_sizes(b2: float) -> dict:
    """Extrapolated critical sizes of bare shapes for buckling b2 (1/cm2):
    slab thickness, sphere radius, infinite-cylinder radius, cube side and
    the least-volume finite cylinder (R, H)."""
    b = math.sqrt(b2)
    r_c = J0_ZERO / math.sqrt(2.0 * b2 / 3.0)
    h_c = math.pi / math.sqrt(b2 / 3.0)
    return {"slab": math.pi / b, "sphere": math.pi / b,
            "cylinder": J0_ZERO / b, "cube": math.sqrt(3.0) * math.pi / b,
            "fcyl_R": r_c, "fcyl_H": h_c}


def volumes(b2: float) -> dict:
    """Critical (extrapolated) volumes of sphere, cube and least-volume
    cylinder for buckling b2."""
    s = critical_sizes(b2)
    return {"sphere": 4.0 / 3.0 * math.pi * s["sphere"] ** 3,
            "cube": s["cube"] ** 3,
            "fcyl": math.pi * s["fcyl_R"] ** 2 * s["fcyl_H"]}


def volume_constants() -> dict:
    """V B^3 of the three shapes (pure numbers): 4 pi^4/3, 3 sqrt3 pi^3,
    3 sqrt3 pi^2 j^2 / 2."""
    return {"sphere": 4.0 * math.pi ** 4 / 3.0,
            "cube": 3.0 * math.sqrt(3.0) * math.pi ** 3,
            "fcyl": 1.5 * math.sqrt(3.0) * math.pi ** 2 * J0_ZERO ** 2}


def cyl_volume_of_x(x: float, b2: float = 1.0) -> float:
    """Volume pi R~^2 H~ of a finite cylinder with buckling b2 when the
    axial part (pi/H~)^2 equals x (0 < x < b2)."""
    r2 = J0_ZERO ** 2 / (b2 - x)
    h = math.pi / math.sqrt(x)
    return math.pi * r2 * h


def surface_ratio_cube_sphere() -> float:
    """Surface of a cube over that of a sphere of the same volume:
    6 / (36 pi)^(1/3)."""
    return 6.0 / (36.0 * math.pi) ** (1.0 / 3.0)


def mean_cos_slab() -> float:
    """Average of cos(pi x/a~) over |x| < a~/2: 2/pi."""
    return 2.0 / math.pi


def mean_j0_disc() -> float:
    """Average of J0(j r/R~) over the disc r < R~: 2 J1(j)/j."""
    return 2.0 * j1(J0_ZERO) / J0_ZERO


def mean_sinc_sphere() -> float:
    """Average of sin(pi r/R~)/(pi r/R~) over the sphere r < R~: 3/pi^2."""
    return 3.0 / math.pi ** 2


def fcyl_peak_to_average(r: float, h: float, d: float) -> tuple:
    """Peak-to-average (radial, axial, total) over the PHYSICAL cylinder
    (radius r, height h) when the flux vanishes at r + d and h + 2d."""
    rt, ht = r + d, h + 2.0 * d
    x = J0_ZERO * r / rt
    radial = 2.0 * j1(x) / x
    y = math.pi * h / (2.0 * ht)
    axial = math.sin(y) / y
    return 1.0 / radial, 1.0 / axial, 1.0 / (radial * axial)


def collapse_two_group(d1, d2, sa1, sa2, nf1, nf2, s12) -> dict:
    """One-group (modified) constants from two-group cell constants:
    L1^2 = D1/(Sa1 + S12), L2^2 = D2/Sa2, M^2 = L1^2 + L2^2 and
    k_inf = (nuSf1 + nuSf2 S12/Sa2)/(Sa1 + S12)."""
    l1 = d1 / (sa1 + s12)
    l2 = d2 / sa2
    p = s12 / (sa1 + s12)                       # fast neutron reaches thermal
    kinf = (nf1 + nf2 * s12 / sa2) / (sa1 + s12)
    return {"L1": l1, "L2": l2, "M2": l1 + l2, "p_slow": p, "kinf": kinf}


def k_two_group(d1, d2, sa1, sa2, nf1, nf2, s12, b2: float) -> float:
    """Bare two-group k with the same buckling in both groups, by counting
    one generation: fast fissions + (reach thermal) x (thermal fissions),
    leakage D_g B^2 added to each group's losses."""
    loss1 = sa1 + s12 + d1 * b2
    return nf1 / loss1 + (s12 / loss1) * nf2 / (sa2 + d2 * b2)


def k_bare(kinf: float, m2: float, b2: float) -> float:
    """k = k_inf / (1 + M^2 B^2) (modified one-group)."""
    return kinf / (1.0 + m2 * b2)
