r"""Chapter 54 model: classroom fire arithmetic.  Pure functions, no I/O.

Every function is a closed form or a short loop that the lessons build by
hand first.  Units: m, kg, s, W or kW (named), K or C (named).  Every
coefficient comes in as an argument; none is a requirement of any standard
(the register group fire is tag c).  Raw strings only (D-964)."""
from __future__ import annotations

import math

# ---------------------------------------------------------------- growth
# [start: growth]


def q_t2(alpha: float, t: float) -> float:
    """t-squared fire: heat release rate in kW, alpha in kW/s^2."""
    return alpha * t * t


def t_to_q(alpha: float, q_kw: float) -> float:
    """Time for a t-squared fire to reach q_kw."""
    return math.sqrt(q_kw / alpha)


def q_profile(alpha: float, t: float, t_cap: float) -> float:
    """t-squared growth that stops growing at t_cap (control, not out)."""
    return alpha * min(t, t_cap) ** 2
# [end: growth]


# ---------------------------------------------------------------- load
# [start: load]
def fire_load_mj(inventory: dict, heat: dict) -> float:
    """Total fire load: sum of mass times heat of combustion, in MJ."""
    return sum(m * heat[k] for k, m in inventory.items())


def fire_load_density(inventory: dict, heat: dict, area: float) -> float:
    """Fire-load density in MJ/m^2 of floor."""
    return fire_load_mj(inventory, heat) / area
# [end: load]


# ---------------------------------------------------------------- opening
# [start: opening]
def neutral_ratio(t_amb: float, t_gas: float) -> float:
    """Neutral plane height over opening height, from inflow = outflow."""
    r = (t_amb / t_gas) ** (1.0 / 3.0)
    return r / (1.0 + r)


def inflow_coeff(cd: float, t_amb: float, t_gas: float, rho_a: float,
                 g: float) -> float:
    """k in  m_in = k W H^1.5  (kg/s, W and H in m)."""
    rho_g = rho_a * t_amb / t_gas
    zn = neutral_ratio(t_amb, t_gas)
    root = math.sqrt(2.0 * g * (rho_a - rho_g) * rho_a)
    return cd * (2.0 / 3.0) * root * zn ** 1.5
# [end: opening]


def vc_hrr_kw(k: float, w: float, h: float, e_air_mj: float) -> float:
    """Ventilation-limited heat release rate in kW."""
    return k * w * h ** 1.5 * e_air_mj * 1000.0


def burn_time_s(load_mj: float, q_kw: float) -> float:
    """Time to burn a load at a steady rate."""
    return load_mj * 1000.0 / q_kw


# ---------------------------------------------------------------- barrier
# [start: furnace]
def furnace_c(t_s: float, t0: float, coef: float) -> float:
    """Classroom furnace curve T0 + coef log10(8 t_min + 1), in C."""
    return t0 + coef * math.log10(8.0 * t_s / 60.0 + 1.0)
# [end: furnace]


# [start: slab]
def slab_back_rise(alpha: float, thick: float, t_end: float, t0: float,
                   coef: float, n: int = 40, crit: float = 140.0):
    """Explicit finite differences, fire face = furnace curve, back face
    insulated.  Returns (time to rise 'crit' K at back face or None, list
    of (t, back rise))."""
    dx = thick / n
    dt = 0.4 * dx * dx / alpha          # stability: alpha dt/dx^2 <= 0.5
    temp = [t0] * (n + 1)
    t, out, hit = 0.0, [], None
    while t < t_end:
        temp[0] = furnace_c(t + dt, t0, coef)
        new = temp[:]
        for i in range(1, n):
            new[i] = temp[i] + alpha * dt / dx ** 2 * (
                temp[i + 1] - 2.0 * temp[i] + temp[i - 1])
        new[n] = temp[n] + 2.0 * alpha * dt / dx ** 2 * (
            temp[n - 1] - temp[n])
        temp, t = new, t + dt
        rise = temp[n] - t0
        out.append((t, rise))
        if hit is None and rise >= crit:
            hit = t
    return hit, out
# [end: slab]


def erfc_temp(x: float, t: float, alpha: float, t0: float, ts: float):
    """Semi-infinite solid, face held at ts from t=0: exact solution."""
    return t0 + (ts - t0) * math.erfc(x / (2.0 * math.sqrt(alpha * t)))


def slab_const_face(alpha: float, thick: float, x_probe: float,
                    t_end: float, t0: float, ts: float, n: int = 120):
    """Same problem as erfc_temp by finite differences, thick slab."""
    dx = thick / n
    steps = math.ceil(t_end / (dx * dx / (6.0 * alpha)))   # r = 1/6: smooth
    dt = t_end / steps                  # lands exactly on t_end
    temp = [t0] * (n + 1)
    for _ in range(steps):
        new = temp[:]
        new[0] = ts
        for i in range(1, n):
            new[i] = temp[i] + alpha * dt / dx ** 2 * (
                temp[i + 1] - 2.0 * temp[i] + temp[i - 1])
        temp = new
    return temp[int(round(x_probe / dx))]


# [start: series]
def series_hold(p_fail_demand: list) -> float:
    """Probability that every element of a series barrier holds."""
    out = 1.0
    for p in p_fail_demand:
        out *= 1.0 - p
    return out
# [end: series]


# ---------------------------------------------------------------- plume
# [start: ceiling]
def ceiling_dt(q_kw: float, h: float, r: float, ct_near: float,
               ct_far: float, rh: float) -> float:
    """Ceiling-jet temperature rise in K (Alpert form, coefficients in)."""
    if q_kw <= 0.0:
        return 0.0
    if r / h <= rh:
        return ct_near * q_kw ** (2.0 / 3.0) / h ** (5.0 / 3.0)
    return ct_far * (q_kw / r) ** (2.0 / 3.0) / h


def ceiling_u(q_kw: float, h: float, r: float, cu_near: float,
              cu_far: float, rh: float) -> float:
    """Ceiling-jet speed in m/s."""
    if q_kw <= 0.0:
        return 0.0
    if r / h <= rh:
        return cu_near * (q_kw / h) ** (1.0 / 3.0)
    return cu_far * q_kw ** (1.0 / 3.0) * math.sqrt(h) / r ** (5.0 / 6.0)
# [end: ceiling]


# [start: lag]
def heat_detector_time(alpha, h, r, rti, act_dt, plume, t_cap=1.0e9,
                       dt=0.05, t_max=900.0):
    """First-order lag dT_d/dt = sqrt(u)/RTI (T_gas - T_d); the time at
    which the element reaches act_dt above ambient (None if never)."""
    td, t = 0.0, 0.0
    while t < t_max:
        q = alpha * min(t, t_cap) ** 2
        tg = ceiling_dt(q, h, r, plume["CT_near"], plume["CT_far"],
                        plume["rH_T"])
        u = ceiling_u(q, h, r, plume["Cu_near"], plume["Cu_far"],
                      plume["rH_u"])
        td += dt * math.sqrt(u) / rti * (tg - td)
        t += dt
        if td >= act_dt:
            return t, q
    return None, None
# [end: lag]


def smoke_detector_time(alpha, q_s_kw, h, r, plume):
    """Fire reaches q_s, then the smoke travels r at the jet speed."""
    t_fire = t_to_q(alpha, q_s_kw)
    u = ceiling_u(q_s_kw, h, r, plume["Cu_near"], plume["Cu_far"],
                  plume["rH_u"])
    return t_fire + r / u


def spurious_2oo2(lam_per_yr: float, window_s: float) -> float:
    """Two detectors both false within a window: rare-event rate (1/yr)."""
    yr = 365.25 * 86400.0
    return 2.0 * lam_per_yr ** 2 * window_s / yr


def miss_1oo2(p: float) -> float:
    """Both of two independent detectors miss."""
    return p * p


# ---------------------------------------------------------------- water
# [start: water]
def absorb_kg_s(q_kw: float, eta: float, cw: float, dtw: float,
                hfg: float) -> float:
    """Water mass flow that carries away a fraction eta of q_kw."""
    return eta * q_kw / (cw * dtw + hfg)


def open_radius(q_kw: float, h: float, act_dt: float, ct_far: float):
    """Radius inside which the far-field ceiling rise exceeds act_dt:
    act_dt = ct_far (q/r)^(2/3)/h  ->  r = q / (act_dt h / ct_far)^1.5."""
    return q_kw / (act_dt * h / ct_far) ** 1.5


def sprinkler_demand_l_min(n_heads: float, density: float,
                           spacing: float) -> float:
    """Flow of n_heads each covering spacing^2 at a density in L/min/m^2."""
    return n_heads * density * spacing * spacing


# [end: water]

# ---------------------------------------------------------------- gas
# [start: gas]
def agent_ratio_vented(y0: float, y: float) -> float:
    """Agent volume over room volume, free outflow, perfect mixing."""
    return math.log(y0 / y)


def agent_ratio_sealed(y0: float, y: float) -> float:
    """Agent volume over room volume added to a closed volume."""
    return y0 / y - 1.0


# [end: gas]

# ---------------------------------------------------------------- smoke
# [start: plume]
def plume_mdot(q_c_kw: float, z: float, c: float, corr: float) -> float:
    """Plume mass flow at height z above the fire (kg/s)."""
    if q_c_kw <= 0.0:
        return 0.0
    return c * q_c_kw ** (1.0 / 3.0) * z ** (5.0 / 3.0) * (
        1.0 + corr * q_c_kw ** (2.0 / 3.0) / z ** (5.0 / 3.0))
# [end: plume]


def layer_time_closed(alpha, area, height, z_end, rho_a, c, conv):
    """t-squared fire, expansion and plume correction dropped: separable ODE.
    (3/2)(z^-2/3 - H^-2/3) = (c (conv alpha)^(1/3) / (rho_a A)) (3/5) t^(5/3)."""
    k = c * (conv * alpha) ** (1.0 / 3.0) / (rho_a * area)
    lhs = 1.5 * (z_end ** (-2.0 / 3.0) - height ** (-2.0 / 3.0))
    return (lhs / (0.6 * k)) ** 0.6


# ---------------------------------------------------------------- pressure
# [start: expansion]
def expansion_flow(q_kw: float, gamma: float, p: float, share: float = 1.0) -> float:
    """Volume leaving minus volume entering (m3/s, each at its own temperature) of a room at constant pressure
    when the part `share` of the fire power stays in the gas: (gamma-1) share Q/(gamma p)."""
    return (gamma - 1.0) * share * q_kw * 1000.0 / (gamma * p)
# [end: expansion]


def leak_dp(vdot: float, cd: float, area: float, rho: float) -> float:
    """Pressure difference that drives vdot through an orifice."""
    return 0.5 * rho * (vdot / (cd * area)) ** 2


def q_flip_kw(pull: float, gamma: float, p: float, share: float = 1.0) -> float:
    """Fire power at which the expansion flow equals a given exhaust flow."""
    return pull * gamma * p / (gamma - 1.0) / 1000.0 / share


def leak_vdot(dp: float, cd: float, area: float, rho: float) -> float:
    """Volume flow through an orifice for a given pressure difference."""
    return cd * area * math.sqrt(2.0 * dp / rho)


# ---------------------------------------------------------------- filter
# [start: filter]
def exhaust_dt(q_conv_kw: float, vdot: float, rho: float, cp: float):
    """Temperature rise of the gas drawn through the filter (K)."""
    return q_conv_kw / (vdot * rho * cp)


def soot_g_s(q_kw: float, hc_mj_kg: float, y_s: float) -> float:
    """Soot mass rate in g/s from heat release, heat of combustion, yield."""
    return q_kw / (hc_mj_kg * 1000.0) * y_s * 1000.0


def filter_dp(dp0: float, kl: float, soot_g: float, area: float) -> float:
    """Linear loading law: pressure drop in Pa."""
    return dp0 + kl * soot_g / area


# [end: filter]

# ---------------------------------------------------------------- egress
# [start: egress]
def travel_time(path: float, v: float) -> float:
    return path / v


def door_queue(n: int, flow_per_m_s: float, width: float) -> float:
    """Time for n people to pass a door of given width."""
    return n / (flow_per_m_s * width)


def monitor_queue(n: int, s_per_person: float) -> float:
    """One personnel monitor in series."""
    return n * s_per_person


# [end: egress]
