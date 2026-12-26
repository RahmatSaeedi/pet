"""Chapter 21 model: convective heat transfer and hot-channel analysis.

Pure functions only (no file I/O): geometry of a plate channel, single-phase
heat-transfer correlations, the laminar parallel-plate solution, the
coolant and wall temperatures along a channel with a chopped-cosine heat
flux, the onset of nucleate boiling (Bergles-Rohsenow; Davis-Anderson
tangency), the onset of flow instability (Whittle-Forgan), critical heat
flux (Zuber/Kutateladze pool form, Mirshak, Sudo-Kaminaga), margins as
power ratios found by bisection, and the deterministic / statistical
combination of hot-channel factors.

Units: SI throughout (m, kg, s, W, K or degC as stated), pressure in bar
where a correlation is written in bar. Every correlation carries its
source in the docstring; companion/ch21 programs and the tests call only
these functions. Teaching model - not a design tool.
"""
from __future__ import annotations

import math
from typing import Callable

G_ACC = 9.80665          # m/s2, standard gravity (CODATA conventional value)


# ---------------------------------------------------------------- geometry

def channel(gap: float, width: float, heated_width: float | None = None,
            heated_faces: int = 2) -> dict:
    """Rectangular channel gap x width (m). Flow area, wetted perimeter,
    hydraulic diameter D_h = 4A/P_w, heated perimeter and heated diameter
    D_he = 4A/P_h (heated_width = meat width on each heated face)."""
    a = gap * width
    pw = 2.0 * (gap + width)
    hw = width if heated_width is None else heated_width
    ph = heated_faces * hw
    return {"A": a, "Pw": pw, "Dh": 4.0 * a / pw, "Ph": ph, "Dhe": 4.0 * a / ph,
            "Dh_slit": 2.0 * gap}


def reynolds(rho: float, v: float, dh: float, mu: float) -> float:
    return rho * v * dh / mu


def prandtl(cp: float, mu: float, k: float) -> float:
    return cp * mu / k


# ---------------------------------------------------- laminar (exact cases)

def poiseuille_profile(y: float, gap: float) -> float:
    """u(y)/u_mean for plane Poiseuille flow between plates at y = 0, gap:
    u/u_mean = 6 (y/g)(1 - y/g)."""
    s = y / gap
    return 6.0 * s * (1.0 - s)


NU_LAM_UHF_2SIDES = 140.0 / 17.0     # parallel plates, uniform flux both walls
NU_LAM_UHF_1SIDE = 70.0 / 13.0       # one wall heated, other adiabatic (5.385)
NU_LAM_UWT_2SIDES = 7.541            # uniform wall temperature (quoted)
F_RE_LAM_PLATES = 96.0               # Darcy f Re for infinite parallel plates


def laminar_nu_numeric(n: int = 4000) -> float:
    """Nu (D_h = 2g) for fully developed laminar flow between parallel plates
    with equal uniform heat flux on both walls, by integrating the energy
    equation numerically (checks 140/17 without the algebra)."""
    # half-channel 0 <= s <= 1 (s = y/h, h = g/2), symmetric about s = 1.
    # u/u_m = 1.5 (2s - s^2) ; d2theta/ds2 = C u/u_m with dtheta/ds(1) = 0.
    # Choose units: q'' = 1, k = 1, h = 1. Energy balance: C = q''*h/(k*h) = 1
    ds = 1.0 / n
    s = [i * ds for i in range(n + 1)]
    u = [1.5 * (2 * x - x * x) for x in s]
    # dtheta/ds = -(1 - integral_0^s u ds') (flux into fluid at the wall = 1)
    cum = [0.0]
    for i in range(1, n + 1):
        cum.append(cum[-1] + 0.5 * (u[i] + u[i - 1]) * ds)
    dth = [-(1.0 - c) for c in cum]
    th = [0.0]
    for i in range(1, n + 1):
        th.append(th[-1] + 0.5 * (dth[i] + dth[i - 1]) * ds)
    # bulk (velocity-weighted) temperature relative to the wall
    num = sum(0.5 * (u[i] * th[i] + u[i - 1] * th[i - 1]) * ds for i in range(1, n + 1))
    den = sum(0.5 * (u[i] + u[i - 1]) * ds for i in range(1, n + 1))
    tb = num / den            # negative: fluid colder than the wall
    h = 1.0 / (-tb)           # q''/(Tw - Tb) with q'' = 1, k = 1, half-gap 1
    return h * 4.0            # Nu on D_h = 2 g = 4 (half-gap units)


# ------------------------------------------------- turbulent correlations

def f_blasius(re: float) -> float:
    """Darcy friction factor of a smooth tube, f = 0.316 Re^-0.25
    (Blasius, 4e3 < Re < 1e5)."""
    return 0.316 * re ** -0.25


def f_mcadams(re: float) -> float:
    """Darcy friction factor f = 0.184 Re^-0.2 (smooth tubes, 3e4-1e6)."""
    return 0.184 * re ** -0.2


def f_petukhov(re: float) -> float:
    """Darcy friction factor (0.790 ln Re - 1.64)^-2 (Petukhov 1970;
    used inside the Gnielinski correlation, 3e3 < Re < 5e6)."""
    return (0.790 * math.log(re) - 1.64) ** -2


def nu_colburn_analogy(re: float, pr: float, f: float) -> float:
    """Reynolds-Colburn analogy: St Pr^(2/3) = f/8 -> Nu = (f/8) Re Pr^(1/3)."""
    return f / 8.0 * re * pr ** (1.0 / 3.0)


def nu_dittus_boelter(re: float, pr: float, n: float = 0.4) -> float:
    """Dittus-Boelter (McAdams form): Nu = 0.023 Re^0.8 Pr^n, n = 0.4 for
    heating of the fluid; properties at the bulk temperature."""
    return 0.023 * re ** 0.8 * pr ** n


def nu_sieder_tate(re: float, pr: float, mu_b: float, mu_w: float) -> float:
    """Sieder-Tate: Nu = 0.027 Re^0.8 Pr^(1/3) (mu_b/mu_w)^0.14, bulk
    properties except mu_w at the wall temperature."""
    return 0.027 * re ** 0.8 * pr ** (1.0 / 3.0) * (mu_b / mu_w) ** 0.14


def nu_gnielinski(re: float, pr: float) -> float:
    """Gnielinski (1976): Nu = (f/8)(Re - 1000) Pr /
    (1 + 12.7 (f/8)^0.5 (Pr^(2/3) - 1)), f from Petukhov."""
    f = f_petukhov(re)
    return (f / 8.0) * (re - 1000.0) * pr / (1.0 + 12.7 * math.sqrt(f / 8.0)
                                              * (pr ** (2.0 / 3.0) - 1.0))


def h_from_nu(nu: float, k: float, dh: float) -> float:
    return nu * k / dh


# ----------------------------------------------- axial shape and profiles

def cosine_he(peak_over_mean: float, height: float) -> float:
    """Extrapolated height H_e of a chopped cosine cos(pi z/H_e) on
    -H/2..H/2 whose peak/mean equals peak_over_mean: x/sin x = F with
    x = pi H/(2 H_e); solved by bisection on 0 < x < pi/2."""
    lo, hi = 1e-9, math.pi / 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid / math.sin(mid) < peak_over_mean:
            lo = mid
        else:
            hi = mid
    x = 0.5 * (lo + hi)
    return math.pi * height / (2.0 * x)


def cosine_peak_over_mean(height: float, he: float) -> float:
    x = math.pi * height / (2.0 * he)
    return x / math.sin(x)


def flux_shape(z: float, height: float, he: float) -> float:
    """q''(z)/q''_mean for a chopped cosine; z measured from the channel
    inlet (0..H). Mean over the height is 1."""
    zc = z - height / 2.0
    return cosine_peak_over_mean(height, he) * math.cos(math.pi * zc / he)


def rise_fraction(z: float, height: float, he: float) -> float:
    """Fraction of the channel's total coolant rise reached at z (0..1):
    [sin(pi zc/H_e) + sin(pi H/2H_e)] / [2 sin(pi H/2H_e)]."""
    zc = z - height / 2.0
    s = math.sin(math.pi * height / (2.0 * he))
    return (math.sin(math.pi * zc / he) + s) / (2.0 * s)


def zmax_wall(height: float, he: float, dT_rise: float, dT_film_max: float) -> float:
    """Position (from the inlet) of the maximum wall temperature when h is
    constant: tan(pi zc/H_e) = (dT_rise / (2 sin(pi H/2H_e))) / dT_film_max."""
    s = math.sin(math.pi * height / (2.0 * he))
    a = dT_rise / (2.0 * s)
    zc = he / math.pi * math.atan(a / dT_film_max)
    return zc + height / 2.0


# ----------------------------------------------------------- boiling: ONB

def bergles_rohsenow_q(dT_sat: float, p_bar: float) -> float:
    """Heat flux (W/m2) at which a wall superheat dT_sat (K) starts boiling:
    q = 1082.9 p^1.156 (1.8 dT_sat)^(2.16/p^0.0234), p in bar (PLTEMP/ANL
    4.2 guide, App. IV; Bergles and Rohsenow 1964)."""
    if dT_sat <= 0:
        return 0.0
    return 1082.9 * p_bar ** 1.156 * (1.8 * dT_sat) ** (2.16 / p_bar ** 0.0234)


def bergles_rohsenow_dT(q: float, p_bar: float) -> float:
    """Inverse: wall superheat (K) at the onset of boiling for heat flux q."""
    n = 2.16 / p_bar ** 0.0234
    return (q / (1082.9 * p_bar ** 1.156)) ** (1.0 / n) / 1.8


def nucleus_superheat(r: float, sigma: float, t_sat_K: float, rho_v: float,
                      h_fg: float) -> float:
    """Superheat (K) a vapour nucleus of radius r needs to be in equilibrium:
    Young-Laplace dp = 2 sigma / r with Clausius-Clapeyron
    dT = T_sat dp / (rho_v h_fg)  ->  dT = 2 sigma T_sat / (r rho_v h_fg)."""
    return 2.0 * sigma * t_sat_K / (r * rho_v * h_fg)


def davis_anderson_q(dT_sat: float, k_l: float, sigma: float, t_sat_K: float,
                     rho_v: float, h_fg: float) -> float:
    """Tangency (Hsu / Davis-Anderson) ONB heat flux:
    q = k_l rho_v h_fg dT_sat^2 / (8 sigma T_sat)."""
    return k_l * rho_v * h_fg * dT_sat ** 2 / (8.0 * sigma * t_sat_K)


def davis_anderson_dT(q: float, k_l: float, sigma: float, t_sat_K: float,
                      rho_v: float, h_fg: float) -> float:
    return math.sqrt(8.0 * sigma * t_sat_K * q / (k_l * rho_v * h_fg))


def tangency_radius(q: float, k_l: float, sigma: float, t_sat_K: float,
                    rho_v: float, h_fg: float) -> float:
    """Radius of the first active nucleus at tangency:
    r* = sqrt(2 sigma T_sat k_l / (rho_v h_fg q))."""
    return math.sqrt(2.0 * sigma * t_sat_K * k_l / (rho_v * h_fg * q))


# ----------------------------------------------------------- boiling: OFI

def whittle_forgan_R(dh: float, l_heated: float, eta: float = 25.0) -> float:
    """Whittle-Forgan: at the onset of flow instability the outlet
    temperature rise ratio (T_out - T_in)/(T_sat - T_in) = 1/(1 + eta D/L)."""
    return 1.0 / (1.0 + eta * dh / l_heated)


def ofi_power_ratio(dT_rise: float, t_in: float, t_sat_out: float, R: float) -> float:
    """Power multiplier (flow fixed) that brings the hot-channel rise to the
    Whittle-Forgan ratio R: r = R (T_sat - T_in) / dT_rise."""
    return R * (t_sat_out - t_in) / dT_rise


# ----------------------------------------------------------- boiling: CHF

def chf_zuber(h_fg: float, rho_l: float, rho_v: float, sigma: float,
              K: float = 0.131) -> float:
    """Pool-boiling CHF on a large flat plate, Kutateladze-Zuber form:
    q = K h_fg rho_v^0.5 [sigma g (rho_l - rho_v)]^0.25 (K = pi/24 = 0.131
    Zuber; 0.149 Lienhard-Dhir)."""
    return K * h_fg * math.sqrt(rho_v) * (sigma * G_ACC * (rho_l - rho_v)) ** 0.25


def chf_mirshak(v: float, dT_sub: float, p_bar: float) -> float:
    """Mirshak, Durant and Towell (1959), SI form (W/m2):
    q = 1.51e6 (1 + 0.1198 v)(1 + 0.00914 dT_sub)(1 + 0.19 p),
    v in m/s, local subcooling in K, p in bar."""
    return 1.51e6 * (1.0 + 0.1198 * v) * (1.0 + 0.00914 * dT_sub) * (1.0 + 0.19 * p_bar)


def laplace_length(sigma: float, rho_l: float, rho_v: float) -> float:
    return math.sqrt(sigma / (G_ACC * (rho_l - rho_v)))


def sk_dimensionless(G: float, q: float, lam: float, rho_l: float, rho_v: float,
                     h_fg: float) -> dict:
    """Sudo-Kaminaga scales: G* = G / sqrt(lam rho_v g drho);
    q* = q / (h_fg sqrt(lam rho_v g drho))."""
    s = math.sqrt(lam * rho_v * G_ACC * (rho_l - rho_v))
    return {"Gstar": G / s, "qstar": q / (h_fg * s), "scale": s}


def chf_sudo_kaminaga(G: float, dT_sub_in: float, dT_sub_out: float, cp: float,
                      lam: float, rho_l: float, rho_v: float, h_fg: float,
                      A: float, Ah: float, width: float,
                      downward: bool = True) -> dict:
    """Sudo-Kaminaga CHF scheme for vertical rectangular channels heated
    from both sides, as restated by Kaminaga, Yamamoto and Sudo (1998),
    pp. 944-947, with the 1998 subcooling term on q*_3 (PLTEMP/ANL 4.2
    App. IV Eq. 4-8 is the same scheme in dimensional form):
      q*_1 = 0.005 |G*|^0.611 (1 + 5000 dT*_out / |G*|)
      q*_2 = (A/Ah) dT*_in |G*|
      q*_3 = 0.7 (A/Ah) sqrt(W/lam) / (1 + (rho_v/rho_l)^0.25)^2 (1 + 3 dT*_in)
      G*_1 = [0.005 / ((A/Ah) dT*_in)]^(1/0.389)
      |G*| >= G*_1: min(q*_1, q*_2); below: downflow max(q*_3, q*_2),
      upflow max(q*_3, 0.005 |G*|^0.611).
    lam is the Laplace length sqrt(sigma/(g drho)); A flow area; Ah heated
    area; W channel width (larger side). Returns every branch and q_CHF
    in W/m2."""
    s = math.sqrt(lam * rho_v * G_ACC * (rho_l - rho_v))
    gs = abs(G) / s
    dti = cp * dT_sub_in / h_fg
    dto = cp * dT_sub_out / h_fg
    q1 = 0.005 * gs ** 0.611 * (1.0 + 5000.0 * dto / gs)
    q2 = (A / Ah) * dti * gs
    q3 = (0.7 * (A / Ah) * math.sqrt(width / lam)
          / (1.0 + (rho_v / rho_l) ** 0.25) ** 2 * (1.0 + 3.0 * dti))
    g1 = (0.005 / ((A / Ah) * dti)) ** (1.0 / 0.389)
    if gs >= g1:
        q, region = min(q1, q2), "III"
    elif downward:
        q, region = max(q3, q2), "II' / I"
    else:
        q, region = max(q3, 0.005 * gs ** 0.611), "II / I"
    return {"Gstar": gs, "dTin": dti, "dTout": dto, "q1": q1, "q2": q2,
            "q3": q3, "G1": g1, "region": region, "qstar": q, "scale": s,
            "q_chf": q * h_fg * s}


# ------------------------------------------------- hot-channel factors

def combine_deterministic(factors: list[float]) -> float:
    """All tolerances at their worst together: F = prod f_i."""
    p = 1.0
    for f in factors:
        p *= f
    return p


def combine_statistical(factors: list[float]) -> float:
    """Independent random sub-factors, each f_i - 1 being the same number
    of standard deviations: F = 1 + sqrt(sum (f_i - 1)^2)."""
    return 1.0 + math.sqrt(sum((f - 1.0) ** 2 for f in factors))


def combine_mixed(systematic: list[float], random_: list[float]) -> float:
    """Systematic sub-factors multiplied, random ones combined in quadrature."""
    return combine_deterministic(systematic) * combine_statistical(random_)


# ------------------------------------------------------------- utilities

def bisect(fun: Callable[[float], float], lo: float, hi: float,
           tol: float = 1e-10, it: int = 200) -> float:
    """Root of fun on [lo, hi] (sign change required)."""
    flo = fun(lo)
    fhi = fun(hi)
    if flo * fhi > 0:
        raise ValueError("no sign change on the bracket")
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = fun(mid)
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


# ------------------------------------------- demand curve (teaching model)

def demand_curve_hem(G: float, q: float, L: float, dh: float, dhe: float,
                     t_in: float, t_sat: float, cp: float, h_fg: float,
                     rho_l: float, rho_v: float, mu_l: float) -> dict:
    """Pressure drop (friction + acceleration, Pa) of a uniformly heated
    channel at mass flux G and heat flux q, homogeneous equilibrium model:
    single-phase liquid until the bulk reaches saturation at z_s, then a
    homogeneous mixture with equilibrium quality x(z) growing linearly.
    Friction factor from Blasius on the liquid Reynolds number (held for
    the mixture: the homogeneous multiplier is 1 + x (rho_l/rho_v - 1)).
    Teaching model only: it ignores subcooled boiling, so it places the
    minimum of the curve near outlet saturation, later than real channels."""
    re = G * dh / mu_l
    f = 0.316 * re ** -0.25
    dTdz = 4.0 * q / (G * cp * dhe)            # bulk rise per metre
    z_s = (t_sat - t_in) / dTdz if dTdz > 0 else float("inf")
    dyn = G * G / (2.0 * rho_l)
    if z_s >= L:
        return {"dp": f * L / dh * dyn, "x_out": 0.0, "z_s": z_s, "dp_f": f * L / dh * dyn,
                "dp_a": 0.0}
    dxdz = 4.0 * q / (G * h_fg * dhe)
    x_out = dxdz * (L - z_s)
    phi = rho_l / rho_v - 1.0
    # friction: single phase on z_s plus integral of (1 + x phi) on L - z_s
    dp_f = f / dh * dyn * (z_s + (L - z_s) + phi * 0.5 * x_out * (L - z_s))
    dp_a = G * G / rho_l * phi * x_out          # G^2 (v_out - v_in)
    return {"dp": dp_f + dp_a, "x_out": x_out, "z_s": z_s, "dp_f": dp_f, "dp_a": dp_a}


def bowring_eta(v_cm_s: float, dT_sub: float, q_W_cm2: float) -> float:
    """INTERATOM / Bowring bubble-detachment parameter eta = V dT_sub / q''
    in cm3 K / (W s) (TECDOC-643 Vol. 2 App. A-1, p. 15)."""
    return v_cm_s * dT_sub / q_W_cm2


def gap_subfactors(t_nom: float, t_hot: float, alpha: float) -> dict:
    """Hot-channel subfactors of a narrower channel at the same pressure
    drop (turbulent, f ~ Re^-alpha; Woodruff TM-28 pp. 4-5):
    velocity ratio (t_hot/t_nom)^((1+alpha)/(2-alpha)),
    F_bulk = (t_nom/t_hot)^(3/(2-alpha)), F_h = (t_nom/t_hot)^((0.4+alpha)/(2-alpha))."""
    r = t_nom / t_hot
    return {"v_ratio": r ** (-(1 + alpha) / (2 - alpha)),
            "F_bulk": r ** (3.0 / (2 - alpha)),
            "F_h": r ** ((0.4 + alpha) / (2 - alpha))}


# ------------------------------------------ exact saturation (review round 1)

def t_sat_if97(p_bar: float, n: list) -> float:
    """Saturation temperature (C) from the IAPWS-IF97 Region-4 backward
    equation T_s(p); n = the ten published coefficients n1..n10."""
    b = (p_bar / 10.0) ** 0.25
    E = b * b + n[2] * b + n[5]
    F = n[0] * b * b + n[3] * b + n[6]
    G = n[1] * b * b + n[4] * b + n[7]
    D = 2.0 * G / (-F - math.sqrt(F * F - 4.0 * E * G))
    return (n[9] + D - math.sqrt((n[9] + D) ** 2 - 4.0 * (n[8] + n[9] * D))) / 2.0 - 273.15


def nucleus_superheat_exact(r: float, sigma: float, p_bar: float, n: list) -> float:
    """Superheat (K) of a nucleus of radius r without linearising the
    saturation curve: T_sat(p + 2 sigma / r) - T_sat(p)."""
    return t_sat_if97(p_bar + 2.0 * sigma / r / 1e5, n) - t_sat_if97(p_bar, n)


def tangency_exact(q: float, k_l: float, sigma: float, p_bar: float, n: list,
                   c_tip: float = 1.0) -> dict:
    """Onset of boiling by tangency with the exact nucleus superheat: the
    smallest wall superheat dT_w for which some radius r satisfies
    dT_w - q (c_tip r)/k_l >= dT_nuc_exact(r), i.e. the minimum over r of
    dT_nuc_exact(r) + q c_tip r / k_l (golden-section search in ln r).
    c_tip: bubble tip at y = c_tip r (1 = hemispherical, 90 deg)."""
    def need(r):
        return nucleus_superheat_exact(r, sigma, p_bar, n) + q * c_tip * r / k_l
    lo, hi = math.log(1e-8), math.log(1e-4)
    gr = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(200):
        if need(math.exp(c)) < need(math.exp(d)):
            b = d
        else:
            a = c
        c, d = b - gr * (b - a), a + gr * (b - a)
    r = math.exp(0.5 * (a + b))
    return {"dT_w": need(r), "r_star": r}


def nu_rule(re: float, pr: float, nu_lam: float) -> float:
    """Teaching selection rule of lesson c-limits (Nu on D_h):
    Re >= 1e4: Dittus-Boelter; 3000 <= Re < 1e4: the smaller of
    Dittus-Boelter and Gnielinski, never below the laminar value;
    2300 < Re < 3000: linear blend in Re between the laminar value at 2300
    and the 3000 value; Re <= 2300: laminar value."""
    if re >= 1e4:
        return nu_dittus_boelter(re, pr)
    def mid(rr):
        return max(min(nu_dittus_boelter(rr, pr), nu_gnielinski(rr, pr)), nu_lam)
    if re >= 3000:
        return mid(re)
    if re > 2300:
        w = (re - 2300.0) / 700.0
        return (1 - w) * nu_lam + w * mid(3000.0)
    return nu_lam
