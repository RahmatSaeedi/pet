r"""Chapter 56 model: pure functions for compressed air, a pneumatic line, gases and heavy loads.

Every function is a closed form or a short numerical step and takes its inputs as arguments;
nothing here reads a file (inputs are read in common.py).  SI units inside, except where a
name says otherwise (_L, _bar, _kJ).  Raw strings only."""
from __future__ import annotations

import math

# ---------------------------------------------------------------- gas basics


def gas_constant(NA: float, kB_eV_K: float, e_C: float) -> float:
    """R = N_A k_B, with k_B converted from eV/K to J/K (both exact in the SI)."""
    return NA * kB_eV_K * e_C


def molar_mass_mix(fractions: dict, masses: dict) -> float:
    """Mole-fraction-weighted molar mass, fractions renormalised to sum 1 (g/mol)."""
    tot = sum(fractions.values())
    return sum(fractions[k] / tot * masses[k] for k in fractions)


def density_ideal(p: float, T: float, M_kg: float, R: float) -> float:
    """rho = p M / (R T)."""
    return p * M_kg / (R * T)


def moles_ideal(p: float, V: float, T: float, R: float, Z: float = 1.0) -> float:
    """n = p V / (Z R T)."""
    return p * V / (Z * R * T)


def z_virial(B2_m3_mol: float, p: float, T: float, R: float) -> float:
    """Two-term virial: Z = 1 + B2 p / (R T)."""
    return 1.0 + B2_m3_mol * p / (R * T)


# ---------------------------------------------------------------- compressed air demand


def free_air_per_stroke_L(V_L: float, p_gauge_bar: float, p_ref: float) -> float:
    """Free-air litres used by one stroke: V * (p_gauge + p_ref) / p_ref (isothermal, ideal gas)."""
    return V_L * (p_gauge_bar * 1.0e5 + p_ref) / p_ref


def demand_items(C: dict, p_gauge_bar: float, p_ref: float, shot_free_L: float) -> list:
    """List of (name, free-air litres per minute) for the classroom consumers."""
    s = free_air_per_stroke_L(C["stroke_V_L"], p_gauge_bar, p_ref)
    d = free_air_per_stroke_L(C["damper_V_L"], p_gauge_bar, p_ref)
    return [
        ("valve actuators", C["stroke_n"] * s * C["stroke_cycles_per_h"] / 60.0),
        ("damper actuators", C["damper_n"] * d * C["damper_cycles_per_h"] / 60.0),
        ("instrument bleed", C["bleed_n"] * C["bleed_L_min"]),
        ("hand tools", C["tool_L_min"] * C["tool_duty"]),
        ("transfer shots", shot_free_L * C["shots_per_h"] / 60.0),
    ]


def capacity_from_use(Q_use: float, leak_share: float, growth: float) -> float:
    """Compressor free-air delivery when leakage is a SHARE OF OUTPUT: Q_use (1+g)/(1-leak)."""
    return Q_use * (1.0 + growth) / (1.0 - leak_share)


def capacity_uplift(Q_use: float, leak_share: float, growth: float) -> float:
    """The other reading of the same word: leakage as an UPLIFT on use."""
    return Q_use * (1.0 + growth) * (1.0 + leak_share)


# ---------------------------------------------------------------- receiver


def receiver_time_s(V_m3: float, p1_bar: float, p2_bar: float, Q_free_L_min: float,
                    p_ref: float) -> float:
    """Time for a receiver to fall from p1 to p2 while drawing Q (free air): V dp / (p_ref Q)."""
    Q = Q_free_L_min / 1000.0 / 60.0
    return V_m3 * (p1_bar - p2_bar) * 1.0e5 / (p_ref * Q)


def cycle_time_s(V_m3: float, dp_bar: float, Qc_L_min: float, Q_L_min: float, p_ref: float) -> float:
    """Load/unload cycle: V dp / p_ref * [1/(Qc-Q) + 1/Q]  (Qc > Q > 0)."""
    Qc, Q = Qc_L_min / 60000.0, Q_L_min / 60000.0
    return V_m3 * dp_bar * 1.0e5 / p_ref * (1.0 / (Qc - Q) + 1.0 / Q)


def receiver_for_starts(Qc_L_min: float, dp_bar: float, starts_per_h: float, p_ref: float) -> float:
    """Smallest receiver (m3) for a start limit: V = t_cycle,min Qc p_ref / (4 dp)."""
    t_cycle = 3600.0 / starts_per_h
    return t_cycle * (Qc_L_min / 60000.0) * p_ref / (4.0 * dp_bar * 1.0e5)


def unavailability_two(u: float, beta: float) -> float:
    """Loss of a duty/standby pair with a beta-factor for common-cause failure."""
    return beta * u + ((1.0 - beta) * u) ** 2


# ---------------------------------------------------------------- moisture


def psat_water_Pa(T_C: float, n_if97: list, if97_fn, L_sub: float, M_w: float, R: float) -> float:
    """Saturation pressure of water (Pa): IF97 region 4 above 0.01 C, an ice extension below it."""
    if T_C >= 0.01:
        return if97_fn(T_C, n_if97) * 1.0e6
    ptp = if97_fn(0.01, n_if97) * 1.0e6
    Ttp = 273.16
    T = T_C + 273.15
    return ptp * math.exp(-(L_sub * M_w / R) * (1.0 / T - 1.0 / Ttp))


def mixing_ratio(p_w: float, p_total: float, Mw_over_Ma: float) -> float:
    """Mass of water per mass of dry air: (Mw/Ma) p_w / (p - p_w)."""
    return Mw_over_Ma * p_w / (p_total - p_w)


def invert_psat(p_target: float, psat_fn, lo: float = -80.0, hi: float = 60.0) -> float:
    """Temperature (C) at which psat equals p_target, by bisection (psat is monotone)."""
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if psat_fn(mid) < p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def stage_product(penetrations: list) -> float:
    """Series stages that remove independently: the penetrations multiply."""
    out = 1.0
    for x in penetrations:
        out *= x
    return out


# ---------------------------------------------------------------- pneumatic line


def line_dp_Pa(f: float, L: float, D: float, rho: float, u: float, k_loss: float = 0.0) -> float:
    """Darcy-Weisbach with local losses: (f L/D + k) rho u^2 / 2."""
    return (f * L / D + k_loss) * 0.5 * rho * u * u


def steady_speed(dp_net: float, L: float, D: float, rho: float, mu: float, k_loss: float,
                 f_fn, u0: float = 20.0) -> tuple:
    """Solve dp_net = (f(Re) L/D + k) rho u^2/2 for u by fixed-point iteration; returns (u, f, Re)."""
    u = u0
    f = 0.02
    re = rho * u * D / mu
    for _ in range(200):
        re = rho * u * D / mu
        f = f_fn(re)
        un = math.sqrt(2.0 * dp_net / (rho * (f * L / D + k_loss)))
        if abs(un - u) < 1.0e-12:
            u = un
            break
        u = un
    re = rho * u * D / mu
    return u, f_fn(re), re


def compressible_flux(p1: float, p2: float, L: float, D: float, f: float, T: float, M_kg: float,
                      R: float, k_loss: float = 0.0) -> float:
    """Mass flux G (kg/(m2 s)) of the isothermal line with friction only:
    G^2 = (p1^2 - p2^2) M D / (f L_eq R T); a local loss k is carried as the extra length k D / f."""
    Leq = L + k_loss * D / f
    return math.sqrt((p1 * p1 - p2 * p2) * M_kg * D / (f * Leq * R * T))


def transit_params(M_eff: float, F0: float, k: float) -> tuple:
    """For M dv/dt = F0 - k v^2: v_ss = sqrt(F0/k), tau = M/sqrt(F0 k)."""
    return math.sqrt(F0 / k), M_eff / math.sqrt(F0 * k)


def transit_time(M_eff: float, F0: float, k: float, L: float) -> float:
    """Closed form for the time to cover L from rest: tau * acosh(exp(k L / M))."""
    vss, tau = transit_params(M_eff, F0, k)
    x = k * L / M_eff
    if x > 600.0:                      # acosh(e^x) ~ x + ln 2 for large x
        return tau * (x + math.log(2.0))
    return tau * math.acosh(math.exp(x))


def transit_time_rk4(M_eff: float, F0: float, k: float, L: float, dt: float = 1.0e-4) -> float:
    """Fourth-order Runge-Kutta for v' = (F0 - k v^2)/M, x' = v; time when x reaches L."""
    t, x, v = 0.0, 0.0, 0.0

    def a(vv):
        return (F0 - k * vv * vv) / M_eff

    while x < L:
        k1v = a(v)
        k1x = v
        k2v = a(v + 0.5 * dt * k1v)
        k2x = v + 0.5 * dt * k1v
        k3v = a(v + 0.5 * dt * k2v)
        k3x = v + 0.5 * dt * k2v
        k4v = a(v + dt * k3v)
        k4x = v + dt * k3v
        xn = x + dt / 6.0 * (k1x + 2 * k2x + 2 * k3x + k4x)
        vn = v + dt / 6.0 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if xn >= L:                    # linear interpolation inside the last step
            frac = (L - x) / (xn - x)
            return t + frac * dt
        t, x, v = t + dt, xn, vn
    return t


# ---------------------------------------------------------------- orifice and purge


def choked_flux(p0: float, T0: float, M_kg: float, gamma: float, R: float) -> float:
    """Mass flux per unit throat area of choked ideal-gas flow (kg/(m2 s))."""
    return p0 * math.sqrt(gamma * M_kg / (R * T0)) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))


def critical_ratio(gamma: float) -> float:
    """p_throat/p0 at choking."""
    return (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def purge_flow(C0: float, V_L: float, gas_L: float) -> float:
    """Perfectly mixed flow-through purge: C = C0 exp(-gas/V)."""
    return C0 * math.exp(-gas_L / V_L)


def purge_cycles(C0: float, r: float, k: int) -> float:
    """k fill-and-vent cycles to absolute pressure ratio r: C = C0 r^-k."""
    return C0 * r ** (-k)


def cycles_needed(C0: float, C: float, r: float) -> int:
    return int(math.ceil(math.log(C0 / C) / math.log(r)))


# ---------------------------------------------------------------- room


def room_o2_steady(y0: float, Qv: float, Qg: float) -> float:
    """Steady oxygen fraction with ventilation Qv and an inert release Qg into a well-mixed room."""
    return y0 * Qv / (Qv + Qg)


def room_o2_time(y0: float, Qv: float, Qg: float, V: float, t: float) -> float:
    """Oxygen fraction t seconds after the release starts (room initially at y0)."""
    ys = room_o2_steady(y0, Qv, Qg)
    return ys + (y0 - ys) * math.exp(-(Qv + Qg) * t / V)


def room_o2_nov(y0: float, Qg: float, V: float, t: float) -> float:
    """No ventilation: y = y0 V/(V + Qg t)  (displaced air leaves; volume constant)."""
    return y0 * math.exp(-Qg * t / V)


def flam_steady(Qg: float, Qv: float) -> float:
    """Steady volume fraction of a flammable released at Qg into ventilation Qv."""
    return Qg / (Qv + Qg)


def flam_time(Qg: float, V: float, target: float) -> float:
    """Time for the mean fraction to reach 'target' with NO ventilation (small-fraction form)."""
    return target * V / Qg


# ---------------------------------------------------------------- heavy loads


def snatch_factor(v_h: float, g: float, delta_st: float) -> float:
    """Peak/static rope force when a taut rope is loaded at hoist speed v_h: 1 + v_h/sqrt(g delta)."""
    return 1.0 + v_h / math.sqrt(g * delta_st)


def slack_factor(h_slack: float, delta_st: float) -> float:
    """Peak/static force after a free fall through h_slack onto an elastic rope: 1 + sqrt(1+2h/delta)."""
    return 1.0 + math.sqrt(1.0 + 2.0 * h_slack / delta_st)


def drop_energy_kJ(mass: float, h: float, g: float) -> float:
    return mass * g * h / 1000.0


def water_params(mass: float, V_env: float, area: float, Cd: float, rho_w: float, g: float) -> tuple:
    """(k, v_t): k = rho_w Cd A / (2 m), terminal speed v_t = sqrt((m - rho_w V) g /(m k))."""
    k = rho_w * Cd * area / (2.0 * mass)
    vt = math.sqrt(max(mass - rho_w * V_env, 0.0) * g / (mass * k))
    return k, vt


def speed_in_water(v0: float, k: float, vt: float, depth: float) -> float:
    """v^2 = vt^2 + (v0^2 - vt^2) exp(-2 k d)  (quadratic drag, no added mass)."""
    return math.sqrt(vt * vt + (v0 * v0 - vt * vt) * math.exp(-2.0 * k * depth))


def speed_in_water_rk4(v0: float, k: float, vt: float, depth: float, g_eff: float, dz: float = 1.0e-3) -> float:
    """Integrate v dv/dz = g_eff - k v^2 downward by RK4 in depth (g_eff = g (1 - rho_w V/m))."""
    v = v0
    n = int(round(depth / dz))

    def f(vv):
        return (g_eff - k * vv * vv) / vv

    for _ in range(n):
        a1 = f(v)
        a2 = f(v + 0.5 * dz * a1)
        a3 = f(v + 0.5 * dz * a2)
        a4 = f(v + dz * a3)
        v += dz / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4)
    return v


def classify(E_kJ: float, E_low: float, E_high: float) -> str:
    """Screening class by energy: A below E_low, B between, C above E_high (placeholders)."""
    if E_kJ <= E_low:
        return "A"
    if E_kJ <= E_high:
        return "B"
    return "C"


def tank_tau(V_tank: float, A_hole: float, Cd: float, gamma: float, M_kg: float, T: float,
             R: float) -> float:
    """Time constant of an isothermal tank emptying through a choked hole: p ~ exp(-t/tau),
    tau = V M / (Cd A psi R T), psi = sqrt(gamma M/(R T)) (2/(gamma+1))^((gamma+1)/(2(gamma-1)))."""
    psi = math.sqrt(gamma * M_kg / (R * T)) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    return V_tank * M_kg / (Cd * A_hole * psi * R * T)


def room_o2_decaying(y0: float, V: float, Qv: float, Qg0: float, tau: float, t_end: float,
                     dt: float = 0.05) -> tuple:
    """Integrate V dy/dt = Qv y0 - (Qv + Qg(t)) y with Qg(t) = Qg0 exp(-t/tau) by RK4;
    returns (y_min, t_at_min)."""
    def rhs(t, y):
        return (Qv * y0 - (Qv + Qg0 * math.exp(-t / tau)) * y) / V
    t, y = 0.0, y0
    ymin, tmin = y0, 0.0
    n = int(round(t_end / dt))
    for _ in range(n):
        k1 = rhs(t, y)
        k2 = rhs(t + 0.5 * dt, y + 0.5 * dt * k1)
        k3 = rhs(t + 0.5 * dt, y + 0.5 * dt * k2)
        k4 = rhs(t + dt, y + dt * k3)
        y += dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        if y < ymin:
            ymin, tmin = y, t
    return ymin, tmin


def hole_free_flow(p0: float, d_mm: float, Cd: float, T: float, M_kg: float, gamma: float, R: float,
                   p_ref: float) -> float:
    """Free-air flow (m3/s at p_ref and T) through a choked round hole of diameter d_mm."""
    A = math.pi / 4.0 * (d_mm * 1.0e-3) ** 2
    return Cd * A * choked_flux(p0, T, M_kg, gamma, R) / (p_ref * M_kg / (R * T))


def empty_time_s(V_m3: float, p1: float, p2: float, q1: float, p_ref: float) -> float:
    """Tank emptying through choked holes: the free flow q is proportional to p, q1 at p1, so
    p = p1 exp(-t/tau), tau = V p1/(p_ref q1); time from p1 to p2 (absolute, Pa)."""
    return V_m3 * p1 / (p_ref * q1) * math.log(p1 / p2)
