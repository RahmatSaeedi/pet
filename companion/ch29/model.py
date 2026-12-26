"""Chapter 29 model: stopping, yield of an energy band, channel ratio and
window rule, activities and purity against time, heat in a target.

Pure functions; data come through homayoun.data. The thick-target integral
and the stopping power of nickel, zinc and yttrium are Chapter 28's
(functions s_metal, sigma_recommended): this chapter applies them.
Units: MeV, mb, S in MeV cm2/g, lengths cm unless the name says otherwise.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from homayoun import data
from homayoun.chapters import load

M3 = load(3, "model")           # channels, thresholds, decay
M28 = load(28, "model")         # stopping power, recommended tables, yield

NA = data.constant("NA_per_mol")
E_CHARGE = data.constant("e_C")
MB = 1.0e-27                    # cm2 per mb
STEP = 0.01                     # MeV, step of every integral over energy

ZN_ISO = ["Zn-64", "Zn-66", "Zn-67", "Zn-68", "Zn-70"]
NI_ISO = ["Ni-58", "Ni-60", "Ni-61", "Ni-62", "Ni-64"]
METAL = {"Ni": "nickel", "Zn": "zinc", "Y": "yttrium"}


# ----------------------------------------------------------- stopping power
def s_fn(material: str):
    """S(E): PSTAR for water, copper, N2, Al, Fe, Ti, Ag, Au, Mo; Chapter 28's
    s_metal (Bethe x ratio interpolated in Z) for Ni, Zn, Y."""
    if material in METAL:
        return M28.s_metal(METAL[material])
    if material in ("water", "copper"):
        return M28.s_of(material, "pstar")
    n = data.nuclear()["stopping_power29"]
    es = [float(x) for x in n["E_MeV"]]
    ss = [float(x) for x in n[{"N2": "N"}.get(material, material)]["S_total"]]
    return lambda e: M28.interp(e, es, ss)


@lru_cache(maxsize=None)
def grid(material: str) -> tuple[np.ndarray, np.ndarray]:
    """(E, S) from 1 to 20 MeV in steps of STEP."""
    e = np.round(np.arange(1.0, 20.0 + STEP / 2, STEP), 6)
    f = s_fn(material)
    return e, np.array([f(float(x)) for x in e])


def S_at(e: float, material: str) -> float:
    return float(s_fn(material)(e))


def _integral(x: np.ndarray, y: np.ndarray, lo: float, hi: float) -> float:
    """Trapezoid between lo and hi on the points x inside, ends interpolated."""
    k = (x > lo) & (x < hi)
    xs = np.concatenate(([lo], x[k], [hi]))
    ys = np.concatenate(([np.interp(lo, x, y)], y[k], [np.interp(hi, x, y)]))
    return float(np.sum(0.5 * (ys[1:] + ys[:-1]) * np.diff(xs)))


def rho_t(e_hi: float, e_lo: float, material: str) -> float:
    """Mass thickness (g/cm2) that slows protons from e_hi to e_lo."""
    e, s = grid(material)
    return _integral(e, 1.0 / s, e_lo, e_hi)


def csda(e_hi: float, material: str) -> float:
    """Range (g/cm2) down to rest, Chapter 28's function."""
    return M28.csda_range(e_hi, s_fn(material))


def energy_after(e_in: float, thickness: float, material: str) -> float:
    """Energy after a mass thickness (g/cm2); 1 MeV floor of the tables."""
    if thickness <= 0:
        return e_in
    if thickness >= rho_t(e_in, 1.0, material):
        return 1.0
    lo, hi = 1.0, e_in
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if rho_t(e_in, mid, material) > thickness:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ----------------------------------------------------------- cross sections
def threshold(key: str, rx=None) -> float:
    if rx is not None:
        return M3.reaction_threshold(rx)
    x = data.nuclear()["cross_sections"]
    if key in x:
        return float(x[key]["tendl_threshold_MeV"])
    # element target (natural copper): the first energy of the table
    return float(data.nuclear()["cross_sections_recommended"][key]["E_MeV"][0])


def has_recommended(key: str) -> bool:
    return key in data.nuclear()["cross_sections_recommended"]


def sigma(key: str, rx=None, basis: str = "best"):
    """sigma(E) table. basis 'best': IAEA recommended where the book holds
    it, else TENDL-2019; 'tendl': always the model library."""
    th = threshold(key, rx)
    if basis == "best" and has_recommended(key):
        return M28.sigma_recommended(key, th)
    return M28.sigma_table(key, th)


@lru_cache(maxsize=None)
def _sig_grid(key: str, th: float, basis: str) -> np.ndarray:
    e = np.round(np.arange(1.0, 20.0 + STEP / 2, STEP), 6)
    if basis == "best" and has_recommended(key):
        xs, ys = M28.sigma_recommended(key, th)
    else:
        xs, ys = M28.sigma_table(key, th)
    return np.interp(e, xs, ys, left=0.0)


def sigma_at(e: float, key: str, rx=None, basis: str = "best") -> float:
    eg = np.round(np.arange(1.0, 20.0 + STEP / 2, STEP), 6)
    return float(np.interp(e, eg, _sig_grid(key, threshold(key, rx), basis)))


def yield_integral(key: str, material: str, e_out: float, e_in: float,
                   rx=None, basis: str = "best") -> float:
    """Integral of sigma/S dE (mb g/cm2)."""
    e, s = grid(material)
    return _integral(e, _sig_grid(key, threshold(key, rx), basis) / s,
                     e_out, e_in)


# [start: thick]
def thick_yield(key: str, material: str, theta_over_m: float, e_out: float,
                e_in: float, rx=None, basis: str = "best") -> float:
    """Nuclei per proton between e_in and e_out: N_A theta/M times the
    integral of sigma/S."""
    return NA * theta_over_m * yield_integral(key, material, e_out, e_in,
                                              rx, basis) * MB
# [end: thick]


def protons_per_uC() -> float:
    return 1.0e-6 / E_CHARGE


def sat_per_uA(y: float, unit: float = 1e9) -> float:
    """Saturation activity (GBq) per microampere for yield y per proton."""
    return y * protons_per_uC() / unit


def eob(y: float, i_uA: float, t_irr_h: float, t_half_h: float) -> float:
    """Activity (Bq) at the end of bombardment."""
    return y * i_uA * protons_per_uC() * M3.saturation_factor(t_irr_h, t_half_h)


# ----------------------------------------------------------- window rule
def e_in_rule(num, den, m_max: float) -> float:
    """Highest energy at which sigma_num/sigma_den <= m_max. num, den are
    callables of E; bisection above the threshold of num."""
    lo, hi = 5.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if num(mid) <= m_max * den(mid):
            lo = mid
        else:
            hi = mid
    return lo


def e_out_rule(key: str, material: str, rx, e_in: float, share: float,
               basis: str = "best") -> float:
    """Exit energy that keeps `share` of the yield between e_in and the
    threshold of the wanted reaction."""
    th = threshold(key, rx)
    full = yield_integral(key, material, th, e_in, rx, basis)
    lo, hi = th, e_in
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if yield_integral(key, material, mid, e_in, rx, basis) > share * full:
            lo = mid
        else:
            hi = mid
    return lo


# ----------------------------------------------------------- purity
def decay_const(t_half_h: float) -> float:
    return math.log(2.0) / t_half_h


def ratio_after(r0: float, t_half_imp_h: float, t_half_prod_h: float,
                t_h: float) -> float:
    """Impurity/product activity ratio t hours after EOB:
    R(t) = R0 exp((lambda_p - lambda_i) t)."""
    return r0 * math.exp((decay_const(t_half_prod_h)
                          - decay_const(t_half_imp_h)) * t_h)


def purity_from_ratios(ratios: list[float]) -> float:
    return 1.0 / (1.0 + sum(ratios))


# ----------------------------------------------------------- heat
def beam_power(i_uA: float, de_mev: float) -> float:
    """W left by i microamperes of protons that lose de MeV: uA times MeV."""
    return i_uA * de_mev


def gaussian_peak_over_mean(spot_radius_sigma: float = 2.0) -> float:
    """Flux on the axis of a round Gaussian beam over P/(pi R^2), with
    R = spot_radius_sigma * sigma: q0 = P/(2 pi sigma^2), so the ratio is
    spot_radius_sigma^2 / 2 (2 for R = 2 sigma), Chapter 28's convention."""
    return spot_radius_sigma ** 2 / 2.0


def volumetric_power(j_uA_cm2: float, s_mass: float, rho: float) -> float:
    """W/cm3 = j[uA/cm2] S[MeV cm2/g] rho[g/cm3]."""
    return j_uA_cm2 * s_mass * rho


def layer_drop(q: float, t: float, k: float) -> float:
    """Temperature drop (K) across a layer that makes its own heat evenly
    and gives all of it, q per unit area, to one face: q t / (2 k)."""
    return q * t / (2.0 * k)
