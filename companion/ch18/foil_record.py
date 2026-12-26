"""The synthetic gold-foil record shared by the foil lessons, WE 18-1, WE 18-2
and the uncertainty budget (A-349, A-350; Chapter 6 in-core position A-100).

Two Al-Au alloy discs (one bare, one in 1 mm Cd) are irradiated together at
the in-core teaching position; each is counted on the 411.8 keV line of
Au-198 after the same decay time. The true rates follow Hogdahl's convention
(eq-ch06-hogdahl) with F_Cd = 1; counts get Poisson noise (fixed seed).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from common import NA, data, i0, lam, model, molar, position, sigma0, t18, gamma_line


@dataclass
class Foil:
    name: str
    mass_au_g: float
    n_t: float
    r_true: float
    counts_expected: float
    counts: int


@dataclass
class Record:
    phi_th: float
    f: float
    phi_epi: float
    lam: float
    t_irr: float
    t_d: float
    t_c: float
    t_live: float
    eps: float
    i_g: float
    i_g_unc: float
    bare: Foil
    cd: Foil


def build(seed: int = 1801) -> Record:
    g = t18("gold_foils")
    phi_th, f = position(g["position"])
    phi_epi = phi_th / f
    rho_al = float(data.reg("materials06.density_Al"))
    vol = math.pi * (g["foil_diameter_cm"] / 2) ** 2 * g["foil_thickness_cm"]
    m_au = rho_al * vol * g["alloy_au_mass_fraction"]
    n_t = model.target_nuclei(m_au, 1.0, molar("Au"), NA)
    s0, ri = sigma0("Au-197") * 1e-24, i0("Au-197") * 1e-24
    r_bare = s0 * phi_th + ri * phi_epi
    r_cd = ri * phi_epi
    lm = lam("Au-198")
    i_g, i_u = gamma_line("Au-198", 411.8)
    t_live = g["t_c_s"] * g["live_fraction"]
    rng = np.random.default_rng(seed)
    foils = []
    for name, r in (("bare", r_bare), ("Cd", r_cd)):
        c_exp = model.counts_from_rate(r, n_t, lm, g["t_irr_s"], g["t_d_s"],
                                       g["t_c_s"], g["eps_peak_412"], i_g)
        c_exp *= g["live_fraction"]          # counts are collected in live time
        foils.append(Foil(name, m_au, n_t, r, c_exp, int(rng.poisson(c_exp))))
    return Record(phi_th, f, phi_epi, lm, g["t_irr_s"], g["t_d_s"], g["t_c_s"],
                  t_live, g["eps_peak_412"], i_g, i_u, foils[0], foils[1])
