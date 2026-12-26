"""Chapter 51 models: openings, leakage, pressure cascades, well-mixed rooms,
airborne nuclides, filters. Every function is a closed form or a small solve that the
lessons derive by hand first."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import fsolve


# ---- openings and leakage -------------------------------------------------
def orifice_Q(A: float, dP: float, Cd: float = 0.6, rho: float = 1.2) -> float:
    """Signed volumetric flow (m3/s) through an opening of area A (m2): Cd A sqrt(2 |dP| / rho)."""
    return math.copysign(Cd * A * math.sqrt(2.0 * abs(dP) / rho), dP)


def leak_coefficient(Q_ref: float, dP_ref: float, n: float) -> float:
    return Q_ref / dP_ref ** n


def leak_Q(C: float, dP: float, n: float) -> float:
    return C * abs(dP) ** n


def fit_power_law(dP, Q):
    """Least squares on ln Q = ln C + n ln dP; returns (C, n)."""
    x, y = np.log(dP), np.log(Q)
    n, lnC = np.polyfit(x, y, 1)
    return math.exp(lnC), n


def dry_air_pressure_rise(E: float, V: float, gamma: float = 1.4) -> float:
    """Pressure rise (Pa) when energy E (J) is added as heat to dry air in a rigid closed volume V (m3)."""
    return (gamma - 1.0) * E / V


def flash_energy_density(mass: float, T_C: float, T_boil_C: float, cp: float, V: float) -> float:
    """Sensible energy above the boiling point per unit building volume, kJ/m3 (zero below boiling)."""
    return max(0.0, mass * cp * (T_C - T_boil_C)) / V


def flash_fraction(T_C: float, T_boil_C: float, cp: float, hfg: float) -> float:
    return max(0.0, cp * (T_C - T_boil_C) / hfg)


# ---- well-mixed room -------------------------------------------------------
def mixed_room(t, S: float, V: float, n_s: float, C0: float = 0.0):
    """C(t) for dC/dt = S/V - n C  (n in 1/s)."""
    Ceq = S / (V * n_s)
    return Ceq + (C0 - Ceq) * np.exp(-n_s * np.asarray(t, dtype=float))


# ---- cascade ---------------------------------------------------------------
def solve_cascade(net: dict, Cd: float = 0.6, rho: float = 1.2, x0=(2.0, -5.0, -10.0)):
    """Three rooms (corridor, lab, cell), outside at 0 Pa. Unknowns: the three room pressures."""
    Qs, Ql, Qh = net["supply_corridor_m3_s"], net["extract_lab_m3_s"], net["extract_cell_m3_s"]
    A_cl, A_lh = net["A_corr_lab_m2"], net["A_lab_cell_m2"]
    A_c0, A_l0, A_h0 = net["A_corr_out_m2"], net["A_lab_out_m2"], net["A_cell_out_m2"]

    def flows(p):
        pc, pl, ph = p
        return dict(cl=orifice_Q(A_cl, pc - pl, Cd, rho), lh=orifice_Q(A_lh, pl - ph, Cd, rho),
                    c0=orifice_Q(A_c0, pc, Cd, rho), l0=orifice_Q(A_l0, pl, Cd, rho),
                    h0=orifice_Q(A_h0, ph, Cd, rho))

    def res(p):
        f = flows(p)
        return [Qs - f["cl"] - f["c0"], f["cl"] - f["lh"] - f["l0"] - Ql, f["lh"] - f["h0"] - Qh]

    p = fsolve(res, list(x0), xtol=1e-13)
    return p, flows(p), res(p)


# ---- thermal and wind ------------------------------------------------------
def stack_pressure(H: float, T_in: float, T_out: float, rho_out: float = 1.2 * 293.15 / 278.15, g: float = 9.80665):
    """Neutral-plane stack difference over height H (m): rho_out g H (T_in - T_out)/T_in."""
    return rho_out * g * H * (T_in - T_out) / T_in


def wind_pressure(u: float, Cp: float, rho: float = 1.2) -> float:
    return 0.5 * rho * Cp * u * u


def door_exchange_velocity(H: float, dT: float, T: float, g: float = 9.80665) -> float:
    return math.sqrt(g * H * dT / T)


# ---- filtration -------------------------------------------------------------
KB = 1.380649e-23


def cunningham(d_um: float, mfp_um: float = 0.066) -> float:
    kn = 2.0 * mfp_um / d_um
    return 1.0 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


def particle_diffusivity(d_um: float, T: float = 293.15, mu: float = 1.81e-5, mfp_um: float = 0.066) -> float:
    d = d_um * 1e-6
    return KB * T * cunningham(d_um, mfp_um) / (3.0 * math.pi * mu * d)


def kuwabara(alpha: float) -> float:
    return -math.log(alpha) / 2.0 - 0.75 + alpha - alpha ** 2 / 4.0


def single_fibre(d_um: float, F: dict) -> tuple:
    """Single-fibre efficiencies (diffusion, interception, impaction, interception while diffusing) as printed in
    Wang, KONA 30 (2013) 256-266, eqs. 1-10. U is the velocity in front of the filter, not between the fibres."""
    a, df, U = F["solidity"], F["d_fibre_um"] * 1e-6, F["face_velocity_cm_s"] * 1e-2
    mu, d = 1.81e-5, d_um * 1e-6
    Ku, R = kuwabara(a), d_um / F["d_fibre_um"]
    Pe = U * df / particle_diffusivity(d_um, F["T_K"], mu, F["mean_free_path_um"])
    ED = 2.7 * Pe ** (-2.0 / 3.0)
    ER = (1 + R) / (2 * Ku) * (2 * math.log(1 + R) - 1 + a + (1 + R) ** -2 * (1 - a / 2) - a / 2 * (1 + R) ** 2)
    Stk = F["particle_density_kg_m3"] * d * d * cunningham(d_um, F["mean_free_path_um"]) * U / (18 * mu * df)
    r = min(R, 0.4)                                    # the bracket is a fit for R below 0.4
    EI = ((29.6 - 28 * a ** 0.62) * r ** 2 - 27.5 * r ** 2.8) * Stk / (2 * Ku) ** 2
    EDR = 1.24 * R ** (2.0 / 3.0) / math.sqrt(Ku * Pe)
    return ED, ER, EI, EDR


def penetration(E: float, F: dict) -> float:
    """P = exp(-4 alpha E t / (pi d_f (1 - alpha)))."""
    return math.exp(-4.0 * F["solidity"] * E * F["thickness_mm"] * 1e-3
                    / (math.pi * F["d_fibre_um"] * 1e-6 * (1.0 - F["solidity"])))


def filter_P(d_um: float, F: dict) -> float:
    return penetration(sum(single_fibre(d_um, F)), F)
