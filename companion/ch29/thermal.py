"""Heat in a target: steady two-dimensional conduction in a cooled plate
(cell-centred finite volumes), the water-side coefficient by Chapter 21's
correlations, onset of nucleate boiling, saturation curve of water.
As a program: worked example 9 (expected/we9.txt)."""
from __future__ import annotations

import math

import numpy as np

import c29 as c
from c29 import Rg, Report


def plate_2d(q: float, w_strip: float, w_plate: float, t: float, k: float,
             h: float, nx: int = 60, nz: int = 24,
             sigma: float | None = None) -> dict:
    """Steady T - T_water (K) in half a plate of width w_plate, thickness t
    (m), cooled below (h) and heated on top. sigma None: flux q (W/m2) on the
    central strip of width w_strip; sigma given: q exp(-x^2/2 sigma^2).
    One balance per cell: sum of g (T_neighbour - T) + heat in = 0."""
    half = w_plate / 2.0
    dx, dz = half / nx, t / nz
    x = (np.arange(nx) + 0.5) * dx
    if sigma is None:
        lo, hi = x - dx / 2, x + dx / 2       # part of each cell under strip
        qx = q * np.clip(w_strip / 2.0 - lo, 0.0, dx) / dx
        del hi
    else:
        qx = q * np.exp(-x ** 2 / (2.0 * sigma ** 2))
    n = nx * nz
    a = np.zeros((n, n))
    b = np.zeros(n)
    gx, gz = k * dz / dx, k * dx / dz
    gb = 1.0 / (dz / 2 / (k * dx) + 1.0 / (h * dx))
    for j in range(nz):                       # j = 0 at the water
        for i in range(nx):
            p = j * nx + i
            for ok, nb, g in ((i > 0, p - 1, gx), (i < nx - 1, p + 1, gx),
                              (j > 0, p - nx, gz), (j < nz - 1, p + nx, gz)):
                if ok:
                    a[p, p] += g
                    a[p, nb] -= g
            if j == 0:
                a[p, p] += gb
            if j == nz - 1:
                b[p] += qx[i] * dx
    T = np.linalg.solve(a, b).reshape(nz, nx)
    top = T[-1] + qx * dz / 2.0 / k
    qw = gb * T[0] / dx
    return {"max": float(top.max()), "x": x, "top": top, "q_water": qw,
            "q_in": float(np.sum(qx) * dx), "q_out": float(np.sum(qw) * dx)}


def two_by_two(q: float, w_strip: float, w_plate: float, t: float, k: float,
               h: float) -> dict:
    """The hand version: 2 x 2 cells in half a plate."""
    return plate_2d(q, w_strip, w_plate, t, k, h, nx=2, nz=2)


def one_d(q: float, t: float, k: float, h: float) -> float:
    """No lateral spreading: q (t/k + 1/h)."""
    return q * (t / k + 1.0 / h)


def water_h(v: float, gap: float, width: float, t_c: float) -> dict:
    """Water-side coefficient of a rectangular channel by Chapter 21's
    selection rule (model.nu_rule): Dittus-Boelter at Re >= 1e4."""
    md = c.ch21()
    ch = md.channel(gap, width, heated_faces=1, heated_width=width)
    p = c.water_props(t_c)
    re = md.reynolds(p["rho"], v, ch["Dh"], p["mu"])
    pr = md.prandtl(p["cp"], p["mu"], p["k"])
    nu_lam = md.NU_LAM_UHF_1SIDE * ch["Dh"] / ch["Dh_slit"]
    out = dict(p, Dh=ch["Dh"], Re=re, Pr=pr,
               Nu_DB=md.nu_dittus_boelter(re, pr),
               Nu_Gn=md.nu_gnielinski(re, pr),
               Nu=md.nu_rule(re, pr, nu_lam))
    for n in ("Nu_DB", "Nu_Gn", "Nu"):
        out["h" + n[2:]] = md.h_from_nu(out[n], p["k"], ch["Dh"])
    return out


def t_sat_c(p_bar: float) -> float:
    """Saturation temperature (C), IAPWS-IF97 (Chapter 21)."""
    return c.ch21().t_sat_if97(p_bar, Rg("ch21_water.if97_region4_n"))


def p_sat_bar(t_c: float) -> float:
    lo, hi = 0.01, 200.0
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if t_sat_c(mid) < t_c else (lo, mid)
    return lo


def onb_flux(h: float, t_in: float, p_bar: float) -> float:
    """Flux (W/m2) at which the wall, T_in + q/h, reaches T_sat plus the
    Bergles-Rohsenow superheat of that flux."""
    md, ts = c.ch21(), t_sat_c(p_bar)
    lo, hi = 1e3, 5e7
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        if t_in + mid / h > ts + md.bergles_rohsenow_dT(mid, p_bar):
            hi = mid
        else:
            lo = mid
    return lo


def we9() -> dict:
    """Spreading in the copper of the zinc target: strip and Gaussian, three
    grids, three backings."""
    import l29f as F
    import setup29 as s
    z = F.zn_case()
    w, tb, h = F.WCH, z["t_back"], z["h"]
    q0 = z["q_tot_peak"]
    out = {"1d": one_d(q0, tb, s.K["Cu"], h), "q0": q0}
    d = s.SPOT_MM / 1e3
    for nx, nz in ((15, 6), (30, 12), (60, 24)):
        out[f"strip{nx}"] = plate_2d(q0, d, w, tb, s.K["Cu"], h, nx, nz)["max"]
        out[f"gauss{nx}"] = plate_2d(q0, d, w, tb, s.K["Cu"], h, nx, nz,
                                     sigma=d / 4)["max"]
    out["2x2"] = two_by_two(q0, d, w, tb, s.K["Cu"], h)["max"]
    for t_mm in (1.0, 2.0, 4.0):
        for mat in ("Cu", "Ag", "Nb"):
            out[f"g_{mat}_{t_mm:g}"] = plate_2d(
                q0, d, w, t_mm / 1e3, s.K[mat], h, sigma=d / 4)["max"]
            out[f"1_{mat}_{t_mm:g}"] = one_d(q0, t_mm / 1e3, s.K[mat], h)
    r = Report()
    for k, v in out.items():
        r.kv(k, v, ".2f")
    r.save("companion/ch29/expected/we9.txt")
    return out


if __name__ == "__main__":
    we9()
