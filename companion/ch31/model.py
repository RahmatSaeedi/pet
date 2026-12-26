"""Chapter 31 model: neutron activation analysis (relative and k0), neutron
transmutation doping of silicon, neutron radiography and beam tubes, and the
allocation of irradiation capacity.

Pure functions; every constant comes from data/ (see common.py). Flux
conventions follow Chapter 6 (D-904): phi_th = n_th v0 (thermal neutrons only),
phi_W = n v0 (all neutrons, Westcott), phi_M = n_th vbar (group flux). The
Hogdahl (f, alpha, Q0) and Westcott (g, s0, r) routes are kept apart.
"""
from __future__ import annotations

import math

import numpy as np

BARN = 1.0e-24
E0 = 0.0253          # eV, energy of a 2200 m/s neutron
T0 = 293.6           # K, kT0 = 0.0253 eV (Chapter 6 conventions)


# --------------------------------------------------------------- activation
def sdc(lam: float, t_irr: float, t_dec: float, t_cnt: float) -> dict:
    """Saturation, decay and counting factors (all in s):
    S = 1 - e^{-lam t_irr}, D = e^{-lam t_dec}, C = (1 - e^{-lam t_c})/(lam t_c)."""
    s = -math.expm1(-lam * t_irr)
    d = math.exp(-lam * t_dec)
    c = -math.expm1(-lam * t_cnt) / (lam * t_cnt)
    return {"S": s, "D": d, "C": c}


def counts(n_target: float, rate: float, lam: float, gamma: float, eff: float,
           t_irr: float, t_dec: float, t_cnt: float) -> float:
    """Net peak counts: N0 R (S/lam) D gamma eps (1 - e^{-lam t_c}).
    n_target atoms, rate per target atom (1/s), gamma per decay, eps peak
    efficiency."""
    f = sdc(lam, t_irr, t_dec, t_cnt)
    return (n_target * rate * f["S"] / lam * f["D"] * gamma * eff
            * (-math.expm1(-lam * t_cnt)))


def specific_count_rate(cnt: float, lam: float, t_irr: float, t_dec: float,
                        t_cnt: float, mass_g: float) -> float:
    """A_sp = N_p / (t_c S D C m): counts per second of counting, corrected to
    end of irradiation and to saturation-free form, per gram of sample."""
    f = sdc(lam, t_irr, t_dec, t_cnt)
    return cnt / (t_cnt * f["S"] * f["D"] * f["C"] * mass_g)


# --------------------------------------------------------------- conventions
def hogdahl_rate(s0_b: float, i0_b: float, phi_th: float, f: float,
                 g: float = 1.0) -> float:
    """Rate per target atom, Hogdahl: sigma0 phi_th (g + Q0/f), 1/s."""
    return (g * s0_b + i0_b / f) * phi_th * BARN


def q0_of(s0_b: float, i0_b: float) -> float:
    return i0_b / s0_b


def q0_alpha(s0_b: float, i0_b: float, er_eV: float, alpha: float,
             e_cd: float = 0.5) -> float:
    """Q0(alpha) = I0(alpha)/sigma0 with the Chapter 6 form of I0(alpha)
    (1/v tail coefficient c = 2 sqrt(E0/E_Cd)); alpha = 0 returns Q0."""
    c = 2.0 * math.sqrt(E0 / e_cd)
    i0a = ((i0_b - c * s0_b) / er_eV ** alpha
           + c * s0_b / ((2.0 * alpha + 1.0) * e_cd ** alpha))
    return i0a / s0_b


def k0_au(m_au: float, th_au: float, gam_au: float, s0_au: float,
          m_x: float, th_x: float, gam_x: float, s0_x: float) -> float:
    """k0,Au(x) = (M_Au th_x gamma_x sigma0_x) / (M_x th_Au gamma_Au sigma0_Au)."""
    return (m_au * th_x * gam_x * s0_x) / (m_x * th_au * gam_au * s0_au)


def conc_k0(asp_x: float, asp_au: float, k0: float, f: float, q0_au: float,
            q0_x: float, eff_au_over_x: float = 1.0) -> float:
    """Mass fraction of x per mass fraction of Au in the comonitor
    (ratio of specific count rates, k0 formula without g and G factors):
    w_x/w_Au = (A_x/A_Au) (1/k0) (f + Q0_Au)/(f + Q0_x) (eps_Au/eps_x)."""
    return (asp_x / asp_au) / k0 * (f + q0_au) / (f + q0_x) * eff_au_over_x


def f_from_cd_ratio(r_cd: float, q0: float, f_cd: float = 1.0) -> float:
    """Chapter 6 inversion R_Cd = (f + Q0)/(F_Cd Q0)  ->  f = (F_Cd R_Cd - 1) Q0."""
    return (f_cd * r_cd - 1.0) * q0


# --------------------------------------------------------------------- NTD
def n_atoms_per_cm3(rho: float, m_molar: float, avogadro: float,
                    abundance: float = 1.0) -> float:
    return rho * avogadro * abundance / m_molar


def p_per_cm3(n30: float, s0_b: float, phi_th: float, t: float,
              epi_factor: float = 1.0) -> float:
    """Phosphorus atoms per cm3 after full decay of Si-31, no burn-up:
    N30 sigma0 phi_th (1 + Q0/f) t."""
    return n30 * s0_b * BARN * phi_th * epi_factor * t


def resistivity(n_cm3: float, mobility: float, e_c: float) -> float:
    """rho = 1 / (q n mu), ohm cm (n-type, fully ionised, no compensation)."""
    return 1.0 / (e_c * n_cm3 * mobility)


def si31_fraction_at_eob(lam: float, t_irr: float) -> float:
    """Si-31 atoms at end of irradiation over the phosphorus that will exist
    after full decay: (1 - e^{-lam t})/(lam t)."""
    x = lam * t_irr
    return -math.expm1(-x) / x


def p_fraction_at(lam: float, t_irr: float, t: float) -> float:
    """Phosphorus present at time t >= t_irr (from the start of irradiation)
    over the final value: 1 - [e^{-lam (t - t_irr)} - e^{-lam t}]/(lam t_irr)."""
    return 1.0 - (math.exp(-lam * (t - t_irr)) - math.exp(-lam * t)) / (lam * t_irr)


def wait_for_residual(lam: float, t_irr: float, eps: float) -> float:
    """Waiting time after EOB until the Si-31 left is eps of the final P:
    t_w = ln[(1 - e^{-lam t_irr}) / (lam t_irr eps)] / lam."""
    return math.log(-math.expm1(-lam * t_irr) / (lam * t_irr * eps)) / lam


def bessel_i0(x: float, terms: int = 40) -> float:
    s, term = 1.0, 1.0
    for k in range(1, terms):
        term *= (x / 2.0) ** 2 / k ** 2
        s += term
    return s


def ingot_axis_over_surface(radius: float, diff_len: float) -> float:
    """Thermal flux on the axis over the flux at the surface of a cylindrical
    ingot (diffusion model, infinite length, flux fixed at the surface):
    1 / I0(R/L)."""
    return 1.0 / bessel_i0(radius / diff_len)


def diffusion_length(d: float, sa: float) -> float:
    return math.sqrt(d / sa)


# ------------------------------------------------------------- radiography
def inlet_to_image(ld: float) -> float:
    """phi_image / phi_inlet = 1/(16 (L/D)^2) for a circular aperture."""
    return 1.0 / (16.0 * ld ** 2)


def unsharpness(gap_cm: float, ld: float) -> float:
    """Geometric unsharpness U_g = l / (L/D), cm."""
    return gap_cm / ld


def transmission(sigma_cm: float, t_cm: float) -> float:
    return math.exp(-sigma_cm * t_cm)


# -------------------------------------------------------------- allocation
def vertices_2d(c, a_ub, b_ub):
    """Maximise c.x s.t. a_ub x <= b_ub, x >= 0 by enumerating the vertices
    (an independent route to scipy.optimize.linprog): every intersection of
    two active constraints that is feasible."""
    import itertools
    a = [list(r) for r in a_ub] + [[-1.0, 0.0], [0.0, -1.0]]
    b = list(b_ub) + [0.0, 0.0]
    best, arg = -1e300, None
    for i, j in itertools.combinations(range(len(a)), 2):
        det = a[i][0] * a[j][1] - a[i][1] * a[j][0]
        if abs(det) < 1e-12:
            continue
        x = (b[i] * a[j][1] - a[i][1] * b[j]) / det
        y = (a[i][0] * b[j] - b[i] * a[j][0]) / det
        if all(r[0] * x + r[1] * y <= bb + 1e-9 for r, bb in zip(a, b)):
            v = c[0] * x + c[1] * y
            if v > best:
                best, arg = v, (x, y)
    return best, arg
