"""Chapter 15 model: reactivity bookkeeping, control-blade physics, rod
interaction, rod-worth curves, peaking factors and core-size scaling.
Pure functions only; programs read the inputs from the register and print.
"""
from __future__ import annotations

import math

from scipy.special import expn
from scipy.optimize import brentq

N_A = 6.02214076e23          # 1/mol (CODATA 2018, exact)
BARN = 1e-24                 # cm^2


# ------------------------------------------------------------------ reactivity

def rho(k: float) -> float:
    """Reactivity of a state: rho = (k - 1)/k = 1 - 1/k."""
    return 1.0 - 1.0 / k


def drho(k_from: float, k_to: float) -> float:
    """Reactivity change from state 'from' to state 'to':
    rho(to) - rho(from) = 1/k_from - 1/k_to (eq-ch15-drho)."""
    return 1.0 / k_from - 1.0 / k_to


def chain(ks: list[float]) -> list[float]:
    """Steps of a chain of states k0 -> k1 -> ... ; their sum equals
    drho(k0, k_last) exactly (telescoping, eq-ch15-telescope)."""
    return [drho(a, b) for a, b in zip(ks[:-1], ks[1:])]


def xenon_equilibrium(y_over_nu: float, phi: float, phi_x: float) -> float:
    """Equilibrium xenon reactivity (magnitude), one-group sense:
    (y/nu) * phi / (phi + phi_X), phi_X = lambda_X / sigma_X (Ch 13/14)."""
    return y_over_nu * phi / (phi + phi_x)


def samarium_equilibrium(y_pm: float, nu: float) -> float:
    """Equilibrium Sm-149 reactivity (magnitude): y_Pm / nu, independent of
    the flux (Ch 14)."""
    return y_pm / nu


# ------------------------------------------------------------------ absorber blades

def number_density(density: float, mass_fraction: float,
                   molar_mass: float) -> float:
    """Atoms per cm^3 of one element in a mixture: rho w N_A / M."""
    return density * mass_fraction * N_A / molar_mass


def sigma_macro(parts: list[tuple[float, float]]) -> float:
    """Macroscopic cross section sum_i N_i sigma_i (N in 1/cm3, sigma in b)."""
    return sum(n * s * BARN for n, s in parts)


def E(n: int, x: float) -> float:
    """Exponential integral E_n(x) (Ch 9 box)."""
    return float(expn(n, x))


def transmission_isotropic(tau: float) -> float:
    """Uncollided transmission of an isotropic (cosine-current) incident
    neutron population through a purely absorbing slab of optical thickness
    tau: T = 2 E_3(tau) (eq-ch15-transmission)."""
    return 2.0 * E(3, tau)


def a_marshak(tau: float) -> float:
    """lambda * Sigma_tr of a thin absorbing slab from diffusion partial
    currents with symmetric fluxes: (2/3)(1 + T)/(1 - T) (eq-ch15-a-diff)."""
    t = transmission_isotropic(tau)
    return (2.0 / 3.0) * (1.0 + t) / (1.0 - t)


def a_anl(tau: float) -> float:
    """ANL's transport-corrected value (TECDOC-643 G-1 Eq. 1):
    0.7104 (1 + 3 E_4(tau)) / (1 - 2 E_3(tau)) (eq-ch15-a-anl)."""
    return 0.7104 * (1.0 + 3.0 * E(4, tau)) / (1.0 - 2.0 * E(3, tau))


def burned_fraction(sigma_b: float, phi: float, seconds: float) -> float:
    """Fraction of absorber atoms transmuted after time t in flux phi:
    1 - exp(-sigma phi t) (sigma in barns)."""
    return 1.0 - math.exp(-sigma_b * BARN * phi * seconds)


# ------------------------------------------------------------------ black sheets in a slab

def k_slab(width: float, kinf: float, m2: float) -> float:
    """One-group bare slab, zero flux on both faces: k = kinf/(1 + M^2 B^2),
    B = pi / width (modified one-group theory, Ch 7)."""
    return kinf / (1.0 + m2 * (math.pi / width) ** 2)


def k_with_sheets(a: float, kinf: float, m2: float, xs: list[float]) -> float:
    """Black sheets at positions xs (0 < x < a) force phi = 0 there: the slab
    becomes independent sub-slabs, and the fundamental mode of the whole is
    that of the widest piece (eq-ch15-k-pieces)."""
    pts = [0.0] + sorted(xs) + [a]
    widest = max(b - c for c, b in zip(pts[:-1], pts[1:]))
    return k_slab(widest, kinf, m2)


def sheet_worth(a: float, kinf: float, m2: float, xs: list[float]) -> float:
    """Reactivity of inserting the sheets: 1/k0 - 1/k (negative)."""
    return drho(k_slab(a, kinf, m2), k_with_sheets(a, kinf, m2, xs))


def interaction_ratio(a: float, kinf: float, m2: float, x1: float, x2: float) -> float:
    """W(1 and 2) / (W(1) + W(2)); < 1 shadowing, > 1 anti-shadowing."""
    w12 = sheet_worth(a, kinf, m2, [x1, x2])
    return w12 / (sheet_worth(a, kinf, m2, [x1]) + sheet_worth(a, kinf, m2, [x2]))


# ------------------------------------------------------------------ rod-worth curves

def sin2_fraction(z: float, h: float) -> float:
    """Fraction of the total worth at insertion depth z in a bare core of
    height h: z/h - sin(2 pi z/h)/(2 pi) (Ch 11 eq-ch11-scurve)."""
    return z / h - math.sin(2 * math.pi * z / h) / (2 * math.pi)


def sin2_differential(z: float, h: float) -> float:
    """dF/dz = (2/h) sin^2(pi z/h) (1/cm)."""
    return 2.0 / h * math.sin(math.pi * z / h) ** 2


def active_fraction(za: float, H: float, delta: float) -> float:
    """sin^2 law written for a rod inserted za into the ACTIVE fuel of
    height H with extrapolation delta at both ends, normalised so that a
    rod at the bottom of the fuel (za = H) has fraction 1
    (eq-ch15-active)."""
    ht = H + 2 * delta
    f0 = sin2_fraction(delta, ht)
    f1 = sin2_fraction(delta + H, ht)
    return (sin2_fraction(delta + za, ht) - f0) / (f1 - f0)


def depth_for_fraction(frac: float, H: float, delta: float) -> float:
    """Insertion depth (cm into the active fuel) at which the active
    sin^2 fraction equals frac (root by Brent's method, cf. bisection)."""
    return brentq(lambda z: active_fraction(z, H, delta) - frac, 0.0, H, xtol=1e-10)


def chopped_cosine_mean(H: float, delta: float) -> float:
    """Mean of cos(pi z / Ht) over the active height (eq-ch15-cos-mean)."""
    ht = H + 2 * delta
    return 2 * ht / (math.pi * H) * math.sin(math.pi * H / (2 * ht))


# ------------------------------------------------------------------ peaking and heat flux

def mean_heat_flux(power_w: float, plates: int, meat_width_cm: float,
                   height_cm: float) -> float:
    """Core-average heat flux on the plate surfaces (W/cm2): all power through
    two faces of every plate over the meat area (eq-ch15-qavg)."""
    return power_w / (plates * 2 * meat_width_cm * height_cm)


def hot_spot_factor(*factors: float) -> float:
    """Product of the peaking factors (radial x local x axial x engineering)."""
    p = 1.0
    for f in factors:
        p *= f
    return p


# ------------------------------------------------------------------ core size

def mean_thermal_flux(power_w: float, fiss_per_j: float, sigma_f: float,
                      volume_cm3: float) -> float:
    """Average flux that yields the power: P c_f / (Sigma_f V)
    (eq-ch15-flux-power)."""
    return power_w * fiss_per_j / (sigma_f * volume_cm3)


def cycle_days(excess: float, reserve: float, loss_per_day: float) -> float:
    """Full-power days until the controllable excess is used:
    (rho_ex - rho_reserve) / (d rho/dt) (linear reactivity loss)."""
    return (excess - reserve) / loss_per_day
