r"""Chapter 49 model: secondary cooling and heat rejection (pure functions).

Every function is a closed form or a short numerical solve; nothing here reads a
file.  Inputs that are teaching assumptions arrive as arguments from common.py
(register group ch49, ledger A-960 ... A-967).  No design value, limit, setpoint
or adequacy criterion appears anywhere.  SI units, temperatures in degC unless a
name says otherwise, enthalpies in J per kg of DRY air.
"""
from __future__ import annotations

import math

import numpy as np

STATIONS4 = (0.1, 0.4, 0.6, 0.9)      # the four tower-practice stations on [0,1], equal weights 1/4 (NOT true Chebyshev nodes)


# ----------------------------------------------------------- saturation law
def if97_psat_MPa(T_C: float, n) -> float:
    """IAPWS-IF97 region 4 saturation pressure from the ten coefficients the book holds."""
    T = T_C + 273.15
    th = T + n[8] / (T - n[9])
    A = th * th + n[0] * th + n[1]
    B = n[2] * th * th + n[3] * th + n[4]
    C = n[5] * th * th + n[6] * th + n[7]
    return (2.0 * C / (-B + math.sqrt(B * B - 4.0 * A * C))) ** 4


class Air:
    """Moist-air relations at one total pressure.  All inputs are passed in."""

    def __init__(self, psat_Pa, P_Pa, Rv, M_air, M_w, cpa, cpv):
        self.psat, self.P = psat_Pa, P_Pa
        self.eps = M_w / M_air
        self.cpa, self.cpv = cpa, cpv
        self.Rv = Rv
        self.h0 = self.latent(0.01)     # J/kg, latent heat near 0 degC (Clausius-Clapeyron)

    # latent heat from the saturation law: h_fg = R_v T^2 dln(p_s)/dT   (ideal vapour, v_liquid neglected)
    def latent(self, T_C):
        d = 1e-3
        dl = (math.log(self.psat(T_C + d)) - math.log(self.psat(T_C - d))) / (2 * d)
        return self.Rv * (T_C + 273.15) ** 2 * dl

    def w_sat(self, T_C):
        ps = self.psat(T_C)
        if ps >= self.P:
            raise ValueError("water at or above its boiling point")
        return self.eps * ps / (self.P - ps)

    def w_from_rh(self, T_C, rh):
        pv = rh * self.psat(T_C)
        return self.eps * pv / (self.P - pv)

    def rh_from_w(self, T_C, w):
        pv = self.P * w / (self.eps + w)
        return pv / self.psat(T_C)

    def h(self, T_C, w):
        return self.cpa * T_C + w * (self.h0 + self.cpv * T_C)

    def T_from_h(self, h, w):
        return (h - w * self.h0) / (self.cpa + w * self.cpv)

    def h_sat(self, T_C):
        return self.h(T_C, self.w_sat(T_C))

    def wetbulb(self, T_C, w, cw=4180.0):
        """Thermodynamic wet-bulb (adiabatic saturation) temperature by bisection:
        h(Ts, ws) - (ws - w) cw Ts = h(T, w)."""
        target = self.h(T_C, w)
        f = lambda Ts: self.h(Ts, self.w_sat(Ts)) - (self.w_sat(Ts) - w) * cw * Ts - target
        lo, hi = -5.0, T_C
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    def wetbulb_gamma(self, T_C, w, A):
        """Psychrometer-equation form: p_s(Tw) - p_v = A P (T - Tw), solved by bisection."""
        pv = self.P * w / (self.eps + w)
        lo, hi = -5.0, T_C
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if self.psat(mid) - pv - A * self.P * (T_C - mid) > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)


# ------------------------------------------------------------------ Merkel
def merkel_integral(Th, Tc, h_in, LG, cw, hs, n=4, four_station=False):
    """Tower characteristic KaV/L = int_Tc^Th cw dT / (hs(T) - h(T)), the air following the
    operating line h = h_in + (L/G) cw (T - Tc).  Midpoint rule with n panels by default
    (four_station=True uses the four tower-practice stations 0.1/0.4/0.6/0.9 with equal
    weights; they are customary in tower work and are not the true Chebyshev nodes)."""
    R = Th - Tc
    if four_station:
        pts = [Tc + f * R for f in STATIONS4]
        dh = [hs(T) - (h_in + LG * cw * (T - Tc)) for T in pts]
        if min(dh) <= 0:
            return float("inf")
        return cw * R * sum(1.0 / d for d in dh) / 4.0
    # Simpson, n even
    n = n + (n % 2)
    xs = [Tc + R * i / n for i in range(n + 1)]
    dh = [hs(T) - (h_in + LG * cw * (T - Tc)) for T in xs]
    if min(dh) <= 0:
        return float("inf")          # the air line crosses the saturation curve: no tower can do this
    fs = [1.0 / d for d in dh]
    s = fs[0] + fs[-1] + 4 * sum(fs[1:-1:2]) + 2 * sum(fs[2:-1:2])
    return cw * R / (3 * n) * s


def merkel_demand(Th, Tc, h_in, LG, cw, hs, **kw):
    return merkel_integral(Th, Tc, h_in, LG, cw, hs, **kw)


def fill_supply(c_fill, LG, n_fill):
    return c_fill * LG ** (-n_fill)


def cold_water(R, h_in, LG, cw, hs, supply, lo, hi):
    """Cold-water temperature Tc at which the Merkel demand equals the fill supply, for a
    fixed range R = Th - Tc (the duty and the water flow fix R).  Bisection on [lo, hi];
    the demand grows without bound as Tc falls towards the wet-bulb."""
    f = lambda Tc: merkel_demand(Tc + R, Tc, h_in, LG, cw, hs, n=200) - supply
    a, b = lo, hi
    if f(a) < 0:
        return a
    if f(b) > 0:
        return float("nan")
    for _ in range(100):
        mid = 0.5 * (a + b)
        if f(mid) > 0:
            a = mid
        else:
            b = mid
    return 0.5 * (a + b)


def max_LG(Th, Tc, h_in, cw, hs, n=400):
    """Largest L/G (= least air) at which the operating line stays at or below the saturation
    curve everywhere on [Tc, Th]: min over T of (hs(T) - h_in)/(cw (T - Tc)).  Returns the
    value and the temperature where the pinch occurs."""
    R = Th - Tc
    best, Tp = float("inf"), Th
    for i in range(1, n + 1):
        T = Tc + R * i / n
        v = (hs(T) - h_in) / (cw * (T - Tc))
        if v < best:
            best, Tp = v, T
    return best, Tp


# --------------------------------------------------- Poppe-type marching model
def poppe(air: Air, Tw_bot, L_bot, G, Ntu, h_in, w_in, cw=4180.0, Lef=1.0, merkel=False, steps=4000):
    """March from the bottom (air in, cold water out) to the top.  State: water T, air
    humidity ratio w, air enthalpy h.  Ntu = hD a V / G.  merkel=True drops the evaporation
    in the water balance and uses the Merkel enthalpy driving force with Lef = 1.
    Lef may be a number or a function of (w_s, w).
    Returns dict with Tw_top, L_top, w_out, h_out, T_air_out."""
    dx = 1.0 / steps
    Tw, w, h, L = Tw_bot, w_in, h_in, L_bot
    for _ in range(steps):
        def rhs(Tw, w, h):
            T = air.T_from_h(h, w)
            ws = air.w_sat(Tw)
            hs = air.h(Tw, ws)
            if merkel:
                dh = Ntu * (hs - h)
                dw = Ntu * (ws - w)
                dTw = G * dh / (L_bot * cw)
            else:
                cpm = air.cpa + w * air.cpv
                dw = Ntu * (ws - w)
                lf = Lef(ws, w) if callable(Lef) else Lef
                dh = Ntu * ((hs - h) + (lf - 1.0) * cpm * (Tw - T))
                Lx = L_bot + G * (w - w_in)
                dTw = G * (dh - cw * Tw * dw) / (Lx * cw)
            return dTw, dw, dh
        # classical RK4 on (Tw, w, h)
        k1 = rhs(Tw, w, h)
        k2 = rhs(Tw + 0.5 * dx * k1[0], w + 0.5 * dx * k1[1], h + 0.5 * dx * k1[2])
        k3 = rhs(Tw + 0.5 * dx * k2[0], w + 0.5 * dx * k2[1], h + 0.5 * dx * k2[2])
        k4 = rhs(Tw + dx * k3[0], w + dx * k3[1], h + dx * k3[2])
        Tw += dx * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0
        w += dx * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0
        h += dx * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6.0
    L_top = L_bot if merkel else L_bot + G * (w - w_in)
    return {"Tw_top": Tw, "L_top": L_top, "w_out": w, "h_out": h, "T_air_out": air.T_from_h(h, w)}


def poppe_cold_for_hot(air, Th, L_top, G, Ntu, h_in, w_in, cw, Lef=1.0, merkel=False, steps=200):
    """Cold-water temperature the marching model delivers for a given hot-water temperature
    and a given HOT-water flow L_top (evaporated water is taken from L_top)."""
    L_bot = L_top
    for _ in range(4):                  # the evaporative loss E depends on the answer: iterate
        a, b = 0.0, Th
        for _ in range(60):
            mid = 0.5 * (a + b)
            try:
                r = poppe(air, mid, L_bot, G, Ntu, h_in, w_in, cw, Lef, merkel, steps=steps)
            except ValueError:
                b = mid
                continue
            if r["Tw_top"] > Th:
                b = mid
            else:
                a = mid
        Tc = 0.5 * (a + b)
        r = poppe(air, Tc, L_bot, G, Ntu, h_in, w_in, cw, Lef, merkel, steps=steps)
        if merkel:
            break
        L_bot = L_top - (r["L_top"] - L_bot)
    return Tc, r, L_bot


# -------------------------------------------------------------- fans, water
def fan_power(G_kg_s, rho_air, dp0, G0, eta):
    """Fan power with pressure drop scaling as the square of the air flow: P = G dp / (rho eta).
    G is DRY air, so rho_air must be kg of dry air per cubic metre of moist air."""
    dp = dp0 * (G_kg_s / G0) ** 2
    return G_kg_s * dp / (rho_air * eta)


def cycles_balance(E, D, C):
    """Make-up and blowdown for cycles of concentration C: B = E/(C-1) - D, M = E + D + B."""
    B = E / (C - 1.0) - D
    return {"B": B, "M": E + D + B}


# --------------------------------------------------------------- drift model
def tau_p(d, rho_w, mu):
    """Relaxation time of a small sphere in the Stokes regime."""
    return rho_w * d * d / (18.0 * mu)


def eliminator_capture(d, U, R, angle_rad, w, n_bends, rho_w, mu):
    """Capture fraction of droplets of diameter d in a blade eliminator, first-order model:
    in one bend of radius R the droplet drifts sideways at the speed tau U^2/R for the time
    R*angle/U, so the sideways displacement is dx = tau U angle (R cancels).  A droplet that
    starts uniformly across the gap w is caught if it starts closer to the wall than dx, so
    one bend catches the fraction min(1, dx/w); n_bends in series are taken as independent."""
    dx = tau_p(d, rho_w, mu) * U * angle_rad
    eta1 = min(1.0, dx / w)
    return 1.0 - (1.0 - eta1) ** n_bends, eta1, dx


def droplet_life(d, T_K, rho_w, Dv, ps, RH, M_w, R):
    """d-squared law: time for a droplet to evaporate fully in air of relative humidity RH."""
    rho_vs = ps * M_w / (R * T_K)
    k = 8.0 * Dv * rho_vs * (1.0 - RH) / rho_w          # d(d^2)/dt = -k
    return d * d / k


# ---------------------------------------------------- stagnant leg, chemostat
def leg_cooling_time_constant(rho, cp, D, U):
    """Lumped time constant of a water-filled cylinder losing heat through its wall: rho cp D/(4 U)."""
    return rho * cp * D / (4.0 * U)


def leg_temperature(t, T0, Tamb, tau):
    return Tamb + (T0 - Tamb) * math.exp(-t / tau)


def washout_rate(blowdown_kg_s, drift_kg_s, volume_kg):
    return (blowdown_kg_s + drift_kg_s) / volume_kg
