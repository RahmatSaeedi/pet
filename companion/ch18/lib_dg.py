"""Helpers of the statistics and uncertainty lessons (groups d and g).

The foil measurement model of the budget lessons is written once here as a
function of its independent inputs, so the GUM gradient (eq-ch18-gum) and
the Monte Carlo propagation use exactly the same model.
"""
from __future__ import annotations

import math

import numpy as np

from common import NA, data, i0, i0_unc, molar, sigma0, sigma0_unc, t18
import foil_record

# names of the independent inputs of the pair model, in a fixed order
INPUTS = ["C_bare", "C_cd", "m_bare", "m_cd", "w_au", "eps", "I_g", "T_half",
          "live_bare", "live_cd", "t_irr", "sigma0", "I0", "F_cd", "G_th"]


def nominal():
    """Nominal values, standard uncertainties (absolute), and a label of
    the evaluation type ('A' or 'B') of every independent input."""
    rec = foil_record.build()
    u = t18("foil_uncertainties")
    g = t18("gold_foils")
    th = data.nuc("Au-198")["half_life"]
    t_half = float(th["value"]) * 86400.0
    t_half_u = float(th["unc"]) * 86400.0
    rect = u["timing_s"] / math.sqrt(3.0)
    m = rec.bare.mass_au_g / g["alloy_au_mass_fraction"]       # alloy mass
    val = {"C_bare": rec.bare.counts, "C_cd": rec.cd.counts, "m_bare": m, "m_cd": m,
           "w_au": g["alloy_au_mass_fraction"], "eps": rec.eps, "I_g": rec.i_g,
           "T_half": t_half, "live_bare": rec.t_live, "live_cd": rec.t_live,
           "t_irr": rec.t_irr, "sigma0": sigma0("Au-197"), "I0": i0("Au-197"),
           "F_cd": 1.0, "G_th": 1.0}
    unc = {"C_bare": math.sqrt(rec.bare.counts), "C_cd": math.sqrt(rec.cd.counts),
           "m_bare": u["mass_rel"] * m, "m_cd": u["mass_rel"] * m,
           "w_au": u["au_fraction_rel"] * val["w_au"], "eps": u["eps_rel"] * rec.eps,
           "I_g": rec.i_g_unc, "T_half": t_half_u,
           "live_bare": u["live_time_rel"] * rec.t_live,
           "live_cd": u["live_time_rel"] * rec.t_live, "t_irr": rect,
           "sigma0": sigma0_unc("Au-197"), "I0": i0_unc("Au-197"),
           "F_cd": u["cd_factor_rel"], "G_th": u["g_th_rel"]}
    kind = {k: "B" for k in INPUTS}
    kind["C_bare"] = kind["C_cd"] = "A"
    return rec, val, unc, kind


def rate(c, m, w, eps, i_g, t_half, live, t_irr, rec):
    """Reaction rate per Au nucleus from net peak counts (eq-ch18-rate with
    the live-time correction); vectorised over numpy arrays."""
    lam = math.log(2.0) / t_half if np.isscalar(t_half) else np.log(2.0) / t_half
    n_t = m * w * NA / molar("Au")
    fs = 1.0 - np.exp(-lam * t_irr)
    fd = np.exp(-lam * rec.t_d)
    fc = (1.0 - np.exp(-lam * rec.t_c)) / (lam * rec.t_c)
    return c * (rec.t_c / live) / (eps * i_g * n_t * fs * fd * fc * rec.t_c)


def pair_model(x: dict, rec):
    """phi_th, phi_epi and R_Cd from the independent inputs (eq-ch06-foils
    with the measured Cd-foil rate; thermal flux divided by G_th)."""
    rb = rate(x["C_bare"], x["m_bare"], x["w_au"], x["eps"], x["I_g"], x["T_half"],
              x["live_bare"], x["t_irr"], rec)
    rc = rate(x["C_cd"], x["m_cd"], x["w_au"], x["eps"], x["I_g"], x["T_half"],
              x["live_cd"], x["t_irr"], rec)
    phi_th = (rb - rc / x["F_cd"]) / (x["sigma0"] * 1e-24) / x["G_th"]
    phi_epi = rc / (x["F_cd"] * x["I0"] * 1e-24)
    return {"r_bare": rb, "r_cd": rc, "R_Cd": rb / rc, "phi_th": phi_th,
            "phi_epi": phi_epi, "f": phi_th / phi_epi}


def gum(func, val: dict, unc: dict, key: str, rel_step: float = 1e-6):
    """Sensitivity coefficients by central differences and the GUM sum of
    squares for independent inputs (eq-ch18-gum). Returns (y, u_y, rows)
    with rows = (input, c_i, c_i u_i)."""
    y0 = func(val)[key]
    rows = []
    for k in INPUTS:
        h = rel_step * (abs(val[k]) if val[k] != 0 else 1.0)
        up, dn = dict(val), dict(val)
        up[k] += h
        dn[k] -= h
        c = (func(up)[key] - func(dn)[key]) / (2 * h)
        rows.append((k, c, c * unc[k]))
    u_y = math.sqrt(sum(r[2] ** 2 for r in rows))
    return y0, u_y, rows


def monte_carlo(func, val: dict, unc: dict, n: int, seed: int, rect_keys=("t_irr",)):
    """Propagation of distributions (JCGM 101): normal inputs, rectangular
    for the keys in rect_keys; Poisson counts approximated as normal."""
    rng = np.random.default_rng(seed)
    x = {}
    for k in INPUTS:
        if k in rect_keys:
            a = unc[k] * math.sqrt(3.0)
            x[k] = val[k] + rng.uniform(-a, a, n)
        else:
            x[k] = val[k] + unc[k] * rng.standard_normal(n)
    return func(x)
