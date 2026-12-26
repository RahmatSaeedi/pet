"""Helpers of the Chapter 14 poison lessons (groups d and e) and of WE 14-1,
14-2 and 14-7. Everything is read through common (register and nuclear
data); no number is typed here except unit conversions.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import data, model

PCM = 1.0e5
H = model.HOUR


def xe_inputs(state: str = "bol", lib: str = "endf") -> dict:
    """Xenon chain constants and the ANL core-average thermal-group flux."""
    xe = c.xenon("U-235", lib)
    phi = c.anl_flux(state)[2]
    return dict(xe=xe, lamI=xe.lp, lamX=xe.lx, gI=xe.gp, gX=xe.gx,
                g=xe.gp + xe.gx, sx=xe.sx, sI=xe.sp, nu=c.nu_u235(), phi=phi,
                phiX=model.phi_x(xe.lx, xe.sx))


def sm_inputs(state: str = "bol", lib: str = "endf") -> dict:
    sm = c.samarium("U-235", lib)
    phi = c.anl_flux(state)[2]
    return dict(sm=sm, lamP=sm.lp, gP=sm.gp, gS=sm.gx, sS=sm.sx, sP=sm.sp,
                nu=c.nu_u235(), phi=phi)


def core_volume_cm3() -> float:
    """Volume of the 25 fuelled lattice positions (pitch x pitch x height)."""
    px, py = (float(v) for v in str(data.reg("hrr.pitch")).split("x"))
    n = data.reg("hrr.n_standard") + data.reg("hrr.n_control")
    return n * (px / 10.0) * (py / 10.0) * data.reg("hrr.active_height") / 10.0


def core_fission_density() -> float:
    """Core-average fission rate density (fissions per cm3 per s) at 10 MW."""
    return c.power_w() * c.fiss_per_joule() / core_volume_cm3()


def rho_of_x(x, f0: float, phi0: float, sx: float, nu: float):
    """Worth (negative) of a xenon density x in a core whose full-power
    fission density is f0 at flux phi0: rho = -sx x / (nu Sigma_f),
    Sigma_f = f0/phi0 (the macroscopic fission cross section does not change
    with power)."""
    return -sx * np.asarray(x, dtype=float) * phi0 / (nu * f0)


def saturation(r: float) -> float:
    """phi/(phi + phi_X) written with r = phi/phi_X."""
    return r / (1.0 + r)


def mixture(fis_split: dict) -> dict:
    """Fission-weighted yields and nu-bar of a fuel whose fissions are shared
    by U-235, U-238, Pu-239 and Pu-241. U-238 takes the U-235 yields and
    nu (no fast-fission yields are stored); Pu-241 takes the Pu-239 yields
    and its own nu."""
    gI = gX = gP = nu = 0.0
    for nuc, w in fis_split.items():
        parent = "Pu-239" if nuc.startswith("Pu") else "U-235"
        a, b = c.xe_yields(parent)
        gI += w * a
        gX += w * b
        gP += w * c.sm_yields(parent)[0]
        nu += w * (c.nu_of(nuc) if nuc in ("U-235", "Pu-239", "Pu-241")
                   else c.nu_u235())
    return dict(gI=gI, gX=gX, g=gI + gX, gP=gP, nu=nu)


def anl_eol_split() -> dict:
    """Fission shares of the ANL EOL core (U-236, Pu-240, Pu-242 folded in
    with U-235 / Pu-239 because their fission rows are tiny)."""
    f = c.anl_balance_eol()["fis"]
    tot = sum(f.values())
    return {"U-235": (f["U-235"] + f["U-236"]) / tot, "U-238": f["U-238"] / tot,
            "Pu-239": (f["Pu-239"] + f["Pu-240"] + f["Pu-242"]) / tot,
            "Pu-241": f["Pu-241"] / tot}


def cosine_core_samples(n_r: int = 400, n_z: int = 400):
    """Relative thermal flux and volume weights of a bare-cylinder shape
    J0(2.405 r/R~) cos(pi z/H~) over the fuelled radius and height, with the
    benchmark's 8 cm savings (R~ = 22.72 + 8, H~ = 60 + 16 cm). Returns
    (shape with volume-weighted mean 1, volume weights)."""
    from scipy.special import j0
    s = float(data.reg("hrr.axial_reflector_savings_cm"))
    r_f = float(data.reg("hrr.fuel_trap_radius_cm"))
    h_f = float(data.reg("hrr.active_height")) / 10.0
    rt, ht = r_f + s, h_f + 2 * s
    r = (np.arange(n_r) + 0.5) * r_f / n_r
    z = (np.arange(n_z) + 0.5) * h_f / n_z - h_f / 2
    fr = j0(2.405 * r / rt)
    fz = np.cos(math.pi * z / ht)
    shape = np.outer(fr, fz)
    w = np.outer(2 * math.pi * r * (r_f / n_r), np.full(n_z, h_f / n_z))
    shape = shape / (np.sum(w * shape) / np.sum(w))
    return shape.ravel(), w.ravel()


def spatial_factor(phi_mean: float, phix: float, weight_power: int = 2) -> dict:
    """Importance-weighted saturation over the cosine core relative to the
    saturation at the mean flux (one group: importance = flux, local poison
    absorption = fission rate x s(phi), so the weight is phi^2)."""
    sh, w = cosine_core_samples()
    s_loc = phi_mean * sh / (phi_mean * sh + phix)
    s_mean = phi_mean / (phi_mean + phix)
    ww = w * sh ** weight_power
    peak = float(sh.max())
    return dict(factor=float(np.sum(ww * s_loc) / np.sum(ww)) / s_mean,
                plain=float(np.sum(w * sh * s_loc) / np.sum(w * sh)) / s_mean,
                peak=peak, s_peak=peak * phi_mean / (peak * phi_mean + phix),
                s_mean=s_mean,
                w2=float(np.sum(w * sh ** 2) / np.sum(w)))


def xe_peak_closed(r: float, lam_i: float, lam_x: float, g_i: float,
                   g_x: float) -> tuple[float, float, float]:
    """Closed form of lesson sec-ch14-e-shutdown, written only with
    r = phi/phi_X: q = (g_I/g)(1 + r) = lam_I I0/(lam_X X0); a peak exists
    if q > 1; t_p = ln[(lam_I/lam_X) (q - 1)/(q - lam_X/lam_I) ... ] is
    computed from dX/dt = 0. Returns (q, t_peak s, X_max/X0)."""
    q = g_i / (g_i + g_x) * (1.0 + r)
    if q <= 1.0:
        return q, 0.0, 1.0
    # X/X0 = (1 + b) e^{-lx t} - b e^{-li t},  b = q lx/(li - lx)
    b = q * lam_x / (lam_i - lam_x)
    # dX/dt = 0:  (1 + b) lx e^{-lx t} = b li e^{-li t}
    tp = math.log(b * lam_i / ((1.0 + b) * lam_x)) / (lam_i - lam_x)
    ratio = (1.0 + b) * math.exp(-lam_x * tp) - b * math.exp(-lam_i * tp)
    return q, tp, ratio


def time_to_fraction(t, y, frac: float) -> float:
    """First time at which y(t)/y_final reaches frac (linear interpolation)."""
    y = np.asarray(y, float) / float(y[-1])
    t = np.asarray(t, float)
    i = int(np.argmax(y >= frac))
    if i == 0:
        return float(t[0])
    return float(t[i - 1] + (frac - y[i - 1]) * (t[i] - t[i - 1]) / (y[i] - y[i - 1]))


def first_crossing(t, y, level: float, start: int = 0) -> float:
    """First time after index start at which y falls to level."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    for i in range(max(start, 1), len(y)):
        if (y[i - 1] - level) * (y[i] - level) <= 0.0 and y[i] != y[i - 1]:
            return float(t[i - 1] + (level - y[i - 1]) * (t[i] - t[i - 1])
                         / (y[i] - y[i - 1]))
    return float("nan")
