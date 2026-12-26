"""Chapter 19 model: heat generation and conduction in plate fuel.

Pure functions only (SI units inside: m, W, K, s); programs read the inputs
from the register and print. Coordinates: x across the plate thickness
(x = 0 at the meat midplane), y across the width, s along the flow measured
from the core midplane (s = -H/2 is the inlet; the HRR flow is downward).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

MEV = 1.602176634e-13          # J per MeV (CODATA 2018, exact)


# ------------------------------------------------------------ heat source

def deposit_bounds(comp: dict) -> tuple[float, float]:
    """Share of the recoverable energy E_R left in the plate: lower bound =
    fragments only, upper bound = everything except the neutron kinetic
    energy (eq-ch19-share). comp: ENDF MT458 components in MeV."""
    er = comp["ER"]
    low = comp["EFR"] / er
    high = (er - comp["ENP"] - comp["END"]) / er
    return low, high


def fission_rate(P: float, E_R_MeV: float) -> float:
    """Fissions per second for thermal power P (W)."""
    return P / (E_R_MeV * MEV)


def q3_mean(P: float, share: float, V: float) -> float:
    """Mean volumetric heat source (W/m3) over volume V (m3) that receives
    the share `share` of the power P (eq-ch19-qppp-mean)."""
    return P * share / V


def q3_from_flux(N235: float, sigma_f_b: float, phi: float, E_R_MeV: float,
                 thermal_share: float = 1.0) -> float:
    """q''' (W/cm3) from N (1/cm3), sigma_f (b), phi_th (n/cm2/s), E_R; the
    thermal_share divides the thermal fission rate to add the fast fissions
    (eq-ch19-qppp-rate)."""
    return N235 * sigma_f_b * 1e-24 * phi * E_R_MeV * MEV / thermal_share


# ------------------------------------------------------------- conduction

def slab_profile(x, q3: float, a: float, k: float, h: float, Tb: float):
    """Symmetric slab |x| <= a with uniform q''' and convection h to Tb on
    both faces (eq-ch19-slab-T)."""
    x = np.asarray(x, dtype=float)
    return Tb + q3 * a / h + q3 * (a * a - x * x) / (2.0 * k)


def composite(q3: float, a: float, c: float, km: float, kc: float, h: float,
              Tb: float, layers=(), h_contact: float | None = None) -> dict:
    """Symmetric meat (half-thickness a) + clad (thickness c) + optional extra
    outer layers [(thickness, k), ...] and an optional meat/clad contact
    conductance. Returns the temperatures at every interface, from the meat
    centre outwards, and the per-area resistances (eq-ch19-resist)."""
    qs = q3 * a                                   # surface heat flux, W/m2
    R = {"meat": a / (2.0 * km)}
    if h_contact:
        R["contact"] = 1.0 / h_contact
    R["clad"] = c / kc
    for i, (t, k) in enumerate(layers):
        R[f"layer{i + 1}"] = t / k
    R["film"] = 1.0 / h
    # temperatures from the water inwards
    order = list(R)
    T = {"bulk": Tb}
    t_now = Tb
    for name in reversed(order):
        t_now += qs * R[name]
        T[name + "_in"] = t_now                   # inner face of that layer
    T["centre"] = T["meat_in"]
    T["meat_surface"] = T["centre"] - qs * R["meat"]
    T["mean_meat"] = T["meat_surface"] + (2.0 / 3.0) * qs * R["meat"]
    return {"qs": qs, "R": R, "T": T, "R_tot": sum(R.values())}


def composite_profile(x, q3, a, c, km, kc, h, Tb):
    """T(x) across the half plate 0 <= x <= a + c (meat parabola, clad line)."""
    x = np.asarray(x, dtype=float)
    qs = q3 * a
    Tw = Tb + qs / h
    Ti = Tw + qs * c / kc
    out = np.where(x <= a, Ti + q3 * (a * a - x * x) / (2 * km),
                   Ti - qs * (x - a) / kc)
    return out


def asym(q3, a, km, RL, RR, TbL, TbR) -> dict:
    """Asymmetric cooling of a meat slab -a..a: RL, RR = clad + film
    (+ layers) per-area resistances of each side to water at TbL, TbR.
    Returns the adiabatic plane x0 (eq-ch19-asym-x0), the heat split
    (eq-ch19-asym-split) and the temperatures."""
    num = a * (RR - RL) - (TbL - TbR) / q3
    den = 2.0 * a / km + RR + RL
    x0 = num / den
    qL, qR = q3 * (a + x0), q3 * (a - x0)
    Tmax = TbR + qR * RR + q3 * (a - x0) ** 2 / (2 * km)
    return {"x0": x0, "qL": qL, "qR": qR, "share_R": qR / (qL + qR),
            "Tmax": Tmax, "TsL": TbL + qL * RL, "TsR": TbR + qR * RR,
            "valid": abs(x0) < a}


def kirchhoff_linear(theta, k0, beta, Tref):
    """Invert the Kirchhoff variable for k = k0 (1 + beta (T - Tref)):
    theta = (T - Tref) + beta (T - Tref)^2 / 2 (eq-ch19-klinear)."""
    if beta == 0.0:
        return Tref + theta
    return Tref + (math.sqrt(1.0 + 2.0 * beta * theta) - 1.0) / beta


def kvar_centre(q3, a, k0, beta, Tref, Ts) -> float:
    """Meat-centre temperature with a linear k(T) and a given meat-surface
    temperature Ts (eq-ch19-kirchhoff)."""
    th_s = (Ts - Tref) + beta * (Ts - Tref) ** 2 / 2.0
    th_c = th_s + q3 * a * a / (2.0 * k0)
    return kirchhoff_linear(th_c, k0, beta, Tref)


def nonuniform_drop_ratio(eps: float) -> float:
    """Centre-to-surface drop of a meat with q''' proportional to cosh(x/lam),
    q'''(a)/q'''(0) = 1 + eps, over the drop of a uniform source with the
    same mean (same surface heat flux): 2 (cosh u - 1)/(u sinh u)
    (eq-ch19-nonuni)."""
    if eps <= 0.0:
        return 1.0
    u = math.acosh(1.0 + eps)
    return 2.0 * (math.cosh(u) - 1.0) / (u * math.sinh(u))


def fin_m(h, k, t) -> float:
    """Fin parameter m = sqrt(2h/(k t)) of a strip of thickness t cooled on
    both faces (eq-ch19-fin-m)."""
    return math.sqrt(2.0 * h / (k * t))


def fin_heat_per_length(h, k, t, b, theta0) -> float:
    """Heat (W per metre of strip length) drawn by a strip of width b with an
    insulated tip whose root is theta0 above the water: k t m theta0 tanh(mb)."""
    m = fin_m(h, k, t)
    return k * t * m * theta0 * math.tanh(m * b)


# ----------------------------------------------------- finite-volume (1-D)

def fv_half_plate(nm: int, nc: int, q3, a, c, km, kc, h, Tb):
    """Cell-centred finite volume on 0 <= x <= a + c: nm meat cells, nc clad
    cells, adiabatic centre, convection at x = a + c. Harmonic face
    conductances (eq-ch19-fv-face). Returns (x_centres, T, T_centre_extrap)."""
    dxm, dxc = a / nm, c / nc
    dx = np.r_[np.full(nm, dxm), np.full(nc, dxc)]
    k = np.r_[np.full(nm, km), np.full(nc, kc)]
    src = np.r_[np.full(nm, q3), np.zeros(nc)] * dx
    n = nm + nc
    xc = np.cumsum(dx) - dx / 2
    A = np.zeros((n, n))
    b = src.copy()
    for i in range(n - 1):
        G = 1.0 / (dx[i] / (2 * k[i]) + dx[i + 1] / (2 * k[i + 1]))
        A[i, i] += G
        A[i + 1, i + 1] += G
        A[i, i + 1] -= G
        A[i + 1, i] -= G
    Gw = 1.0 / (dx[-1] / (2 * k[-1]) + 1.0 / h)
    A[-1, -1] += Gw
    b[-1] += Gw * Tb
    T = np.linalg.solve(A, b)
    # centre value: the parabola through the first cell (dT/dx = 0 at x = 0)
    Tc = T[0] + q3 * (dxm / 2) ** 2 / (2 * km)
    return xc, T, Tc


def fv_2d(q3, a, c, km, kc, h, Tb, half_w, margin, nxm, nxc, ny,
          k_frame=None):
    """2-D cell-centred finite volume on the quarter cross-section
    0 <= x <= a + c, 0 <= y <= half_w + margin. The meat occupies
    x <= a, y <= half_w; the rest is aluminium (clad, and the frame beside
    the meat with conductivity k_frame, default kc). Faces x = 0, y = 0 and
    the far edge y = half_w + margin are adiabatic; x = a + c convects.
    Returns (xc, yc, T[ix, iy])."""
    kf = kc if k_frame is None else k_frame
    dxs = np.r_[np.full(nxm, a / nxm), np.full(nxc, c / nxc)]
    # y mesh: graded towards the meat edge
    ny_in = int(ny * 0.7)
    ny_out = ny - ny_in
    y_in = half_w * (1 - (1 - np.linspace(0, 1, ny_in + 1)) ** 2)
    y_out = half_w + margin * np.linspace(0, 1, ny_out + 1)[1:]
    yf = np.r_[y_in, y_out]
    dys = np.diff(yf)
    xf = np.r_[0.0, np.cumsum(dxs)]
    xc = 0.5 * (xf[1:] + xf[:-1])
    yc = 0.5 * (yf[1:] + yf[:-1])
    nx, nyy = len(dxs), len(dys)
    kk = np.empty((nx, nyy))
    qq = np.zeros((nx, nyy))
    for i in range(nx):
        for j in range(nyy):
            inmeat_x = i < nxm
            inmeat_y = yc[j] < half_w
            if inmeat_x and inmeat_y:
                kk[i, j], qq[i, j] = km, q3
            elif inmeat_x:
                kk[i, j] = kf
            else:
                kk[i, j] = kc
    N = nx * nyy
    A = lil_matrix((N, N))
    b = np.zeros(N)

    def idx(i, j):
        return i * nyy + j

    for i in range(nx):
        for j in range(nyy):
            p = idx(i, j)
            b[p] += qq[i, j] * dxs[i] * dys[j]
            if i + 1 < nx:
                G = dys[j] / (dxs[i] / (2 * kk[i, j]) + dxs[i + 1] / (2 * kk[i + 1, j]))
                q = idx(i + 1, j)
                A[p, p] += G
                A[q, q] += G
                A[p, q] -= G
                A[q, p] -= G
            else:
                G = dys[j] / (dxs[i] / (2 * kk[i, j]) + 1.0 / h)
                A[p, p] += G
                b[p] += G * Tb
            if j + 1 < nyy:
                G = dxs[i] / (dys[j] / (2 * kk[i, j]) + dys[j + 1] / (2 * kk[i, j + 1]))
                q = idx(i, j + 1)
                A[p, p] += G
                A[q, q] += G
                A[p, q] -= G
                A[q, p] -= G
    T = spsolve(A.tocsr(), b).reshape(nx, nyy)
    return xc, yc, T, dxs, dys


# ------------------------------------------------------------- transient

def biot_roots(Bi: float, n: int = 3) -> list[float]:
    """First n roots of lambda tan(lambda) = Bi (slab, convection on the
    face, symmetry at the centre) (eq-ch19-biot-eig), by bracketing."""
    roots = []
    for k in range(n):
        lo = k * math.pi + 1e-12
        hi = k * math.pi + math.pi / 2 - 1e-12
        roots.append(brentq(lambda l: l * math.tan(l) - Bi, lo, hi))
    return roots


def fv_transient(nm, nc, q3_old, q3_new, a, c, km, kc, rc_m, rc_c, h, Tb,
                 t_end, nt):
    """Implicit-Euler finite volume of the half plate after a step of q'''
    at t = 0 from the steady state of q3_old. rc = rho*cp (J/m3/K).
    Returns (t, T_centre(t), T_wall(t))."""
    dxm, dxc = a / nm, c / nc
    dx = np.r_[np.full(nm, dxm), np.full(nc, dxc)]
    k = np.r_[np.full(nm, km), np.full(nc, kc)]
    rc = np.r_[np.full(nm, rc_m), np.full(nc, rc_c)]
    n = nm + nc
    A = np.zeros((n, n))
    for i in range(n - 1):
        G = 1.0 / (dx[i] / (2 * k[i]) + dx[i + 1] / (2 * k[i + 1]))
        A[i, i] += G
        A[i + 1, i + 1] += G
        A[i, i + 1] -= G
        A[i + 1, i] -= G
    Gw = 1.0 / (dx[-1] / (2 * k[-1]) + 1.0 / h)
    A[-1, -1] += Gw

    def rhs(q3):
        b = np.r_[np.full(nm, q3), np.zeros(nc)] * dx
        b[-1] += Gw * Tb
        return b

    T = np.linalg.solve(A, rhs(q3_old))
    dt = t_end / nt
    M = np.diag(rc * dx / dt)
    LHS = M + A
    b_new = rhs(q3_new)
    def wall(TT):
        return Tb + Gw * (TT[-1] - Tb) / h        # face temperature
    ts, tc, tw = [0.0], [T[0]], [wall(T)]
    for step in range(1, nt + 1):
        T = np.linalg.solve(LHS, M @ T + b_new)
        ts.append(step * dt)
        tc.append(T[0])
        tw.append(wall(T))
    return np.array(ts), np.array(tc), np.array(tw)


# --------------------------------------------------------------- axial

def chopped_cosine_fz(H: float, Ht: float) -> float:
    """Peak over mean of cos(pi s/Ht) on |s| <= H/2 (eq-ch19-fz)."""
    u = math.pi * H / (2.0 * Ht)
    return u / math.sin(u)


def delta_for_fz(H: float, fz: float) -> float:
    """Extrapolation length delta (Ht = H + 2 delta) giving peak/mean fz."""
    f = lambda d: chopped_cosine_fz(H, H + 2 * d) - fz
    return brentq(f, 1e-6, 10 * H)


def coolant_T(s, Tin, dT, H, Ht):
    """Bulk water temperature along the flow, s from the midplane, inlet at
    s = -H/2, total rise dT (eq-ch19-coolant)."""
    s = np.asarray(s, dtype=float)
    sh = math.sin(math.pi * H / (2 * Ht))
    return Tin + 0.5 * dT * (1.0 + np.sin(math.pi * s / Ht) / sh)


def s_max(dT, q0, R, H, Ht) -> float:
    """Position (from the midplane, along the flow) of the maximum of
    T_b + q''(s) R with q'' = q0 cos(pi s/Ht) (eq-ch19-zmax)."""
    sh = math.sin(math.pi * H / (2 * Ht))
    return Ht / math.pi * math.atan(dT / (2.0 * q0 * R * sh))


def axial_profile(s, Tin, dT, q0, R, H, Ht):
    """T_b(s) + q0 cos(pi s/Ht) R: wall (R = 1/h) or meat centre (R = R_tot)."""
    s = np.asarray(s, dtype=float)
    return coolant_T(s, Tin, dT, H, Ht) + q0 * np.cos(math.pi * s / Ht) * R


def axial_numeric(z, shape, Tin, dT, qmean, R, H=None):
    """Arbitrary axial shape (mean 1) on heights z (bottom = 0, inlet at the
    TOP for downward flow): trapezoidal integration of the enthalpy rise.
    Returns (Tb, T = Tb + qmean*shape*R) at each z. With H the points are cell
    centres of a fuel of height H: the two half cells at the ends are added."""
    z = np.asarray(z, dtype=float)
    f = np.asarray(shape, dtype=float)
    # integrate from the top (z max) downwards
    zr, fr = z[::-1], f[::-1]
    cum = np.r_[0.0, np.cumsum(0.5 * (fr[1:] + fr[:-1]) * np.abs(np.diff(zr)))]
    tot = cum[-1]
    if H is not None:
        first = fr[0] * (H - zr[0])
        cum, tot = cum + first, tot + first + fr[-1] * zr[-1]
    Tb_r = Tin + dT * cum / tot
    Tb = Tb_r[::-1]
    return Tb, Tb + qmean * f * R


# ------------------------------------------------------ effective conductivity

def wiener_bounds(km: float, kd: float, phi: float) -> tuple[float, float]:
    """Series (lower) and parallel (upper) bounds of a two-phase medium with
    dispersed volume fraction phi (eq-ch19-bounds)."""
    lower = 1.0 / ((1 - phi) / km + phi / kd) if kd > 0 else 0.0
    upper = (1 - phi) * km + phi * kd
    return lower, upper


def maxwell(km: float, kd: float, phi: float) -> float:
    """Maxwell's formula for spheres of conductivity kd dispersed at volume
    fraction phi in a matrix km (eq-ch19-maxwell)."""
    return km * (2 * km + kd - 2 * phi * (km - kd)) / (2 * km + kd + phi * (km - kd))


def maxwell_phi(km: float, kd: float, keff: float) -> float:
    """Dispersed fraction that makes Maxwell's formula give keff."""
    r = keff / km
    # r (2km + kd + phi(km - kd)) = 2km + kd - 2 phi (km - kd)
    d = km - kd
    return (2 * km + kd) * (1 - r) / (d * (r + 2))


def fission_density(burnup: float, N235: float, sf: float, sg: float) -> float:
    """Fissions per cm3 after a U-235 burnup fraction `burnup` (share of the
    initial U-235 atoms destroyed); the fission share sigma_f/sigma_a of the
    destroyed atoms (eq-ch19-fission-density)."""
    return burnup * N235 * sf / (sf + sg)


def oxide_drop(qs: float, t_ox: float, k_ox: float) -> float:
    """Temperature drop across an oxide layer (eq-ch19-oxide)."""
    return qs * t_ox / k_ox
