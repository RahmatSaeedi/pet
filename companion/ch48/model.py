"""Chapter 48 model: pool and primary cooling system (pure functions).

Every function is a closed form or a short numerical solve; nothing here reads
a file.  Inputs that are teaching assumptions arrive as arguments from
common.py (register group ch48, ledger A-940 ... A-954).  No limit, setpoint
or adequacy criterion appears anywhere.  SI units throughout unless a name
says otherwise.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

G = 9.80665          # m/s2, standard gravity (exact by definition)
P_ATM = 101325.0     # Pa, standard atmosphere (exact by definition)
R_UNIV = 8.314462618  # J/(mol K)
M_WATER = 0.01801528  # kg/mol
N_A = 6.02214076e23   # 1/mol


# ------------------------------------------------------------- energy balance
def delta_T(P_W: float, m_dot: float, cp: float) -> float:
    """Temperature rise of a stream carrying P_W: dT = P / (m_dot cp)."""
    return P_W / (m_dot * cp)


def mass_flow(P_W: float, dT: float, cp: float) -> float:
    return P_W / (cp * dT)


# ------------------------------------------------------------ heat exchangers
def lmtd_counter(Th_in, Th_out, Tc_in, Tc_out):
    """Log-mean temperature difference of a counterflow exchanger."""
    d1 = Th_in - Tc_out
    d2 = Th_out - Tc_in
    if abs(d1 - d2) < 1e-9 * max(abs(d1), abs(d2), 1.0):
        return 0.5 * (d1 + d2)
    return (d1 - d2) / math.log(d1 / d2)


def lmtd_parallel(Th_in, Th_out, Tc_in, Tc_out):
    d1 = Th_in - Tc_in
    d2 = Th_out - Tc_out
    if abs(d1 - d2) < 1e-9 * max(abs(d1), abs(d2), 1.0):
        return 0.5 * (d1 + d2)
    return (d1 - d2) / math.log(d1 / d2)


def eff_counter(NTU: float, Cr: float) -> float:
    """Effectiveness of a counterflow exchanger, built in lesson d-ntu."""
    if abs(1.0 - Cr) < 1e-12:
        return NTU / (1.0 + NTU)
    e = math.exp(-NTU * (1.0 - Cr))
    return (1.0 - e) / (1.0 - Cr * e)


def eff_parallel(NTU: float, Cr: float) -> float:
    return (1.0 - math.exp(-NTU * (1.0 + Cr))) / (1.0 + Cr)


def ntu_counter(eps: float, Cr: float) -> float:
    """Inverse of eff_counter."""
    if abs(1.0 - Cr) < 1e-12:
        return eps / (1.0 - eps)
    return math.log((1.0 - eps * Cr) / (1.0 - eps)) / (1.0 - Cr)


def hx_outlets(Th_in, Tc_in, Ch, Cc, UA):
    """Outlet temperatures of a counterflow exchanger from UA (rating)."""
    Cmin, Cmax = min(Ch, Cc), max(Ch, Cc)
    eps = eff_counter(UA / Cmin, Cmin / Cmax)
    q = eps * Cmin * (Th_in - Tc_in)
    return Th_in - q / Ch, Tc_in + q / Cc, q


def reynolds(rho, v, Dh, mu):
    return rho * v * Dh / mu


def nusselt_plate(Re, Pr, C, a, b):
    return C * Re ** a * Pr ** b


def overall_U(h_hot, h_cold, t_plate, k_plate, Rf_each):
    """1/U = 1/h_h + R_f + t/k + R_f + 1/h_c  (per unit plate area)."""
    return 1.0 / (1.0 / h_hot + Rf_each + t_plate / k_plate + Rf_each + 1.0 / h_cold)


def plate_dp(f_C, f_exp, Re, L, Dh, rho, v, port_K, v_port):
    """Channel friction plus two ports: dp = f (L/Dh) rho v^2/2 + 2 K rho vp^2/2."""
    f = f_C * Re ** f_exp
    return f * L / Dh * rho * v * v / 2.0 + 2.0 * port_K * rho * v_port ** 2 / 2.0


# ------------------------------------------------------------------ piping
def friction_colebrook(Re, rel_rough):
    """Darcy friction factor from the Colebrook relation (implicit), turbulent."""
    f0 = friction_swamee_jain(Re, rel_rough)
    fn = lambda x: 1.0 / math.sqrt(x) + 2.0 * math.log10(rel_rough / 3.7 + 2.51 / (Re * math.sqrt(x)))
    return optimize.brentq(fn, 0.25 * f0, 4.0 * f0, xtol=1e-14)


def friction_swamee_jain(Re, rel_rough):
    """Explicit approximation of Colebrook (valid roughly 5e3<Re<1e8)."""
    return 0.25 / math.log10(rel_rough / 3.7 + 5.74 / Re ** 0.9) ** 2


def friction_blasius(Re):
    return 0.3164 * Re ** -0.25


def friction_laminar(Re):
    return 64.0 / Re


def head_loss(f, L, D, K_sum, v):
    """Head (m of fluid) lost in a pipe with fittings: (f L/D + sum K) v^2/(2g)."""
    return (f * L / D + K_sum) * v * v / (2.0 * G)


def area_circle(D):
    return math.pi * D * D / 4.0


# ------------------------------------------------------------ system and pump
def system_head(Q, H_static, K_sys):
    """H = H_static + K_sys Q^2 (Q in m3/s)."""
    return H_static + K_sys * Q * Q


def pump_head(Q, H0, a):
    return H0 - a * Q * Q


def operating_point(H0, a, H_static, K_sys):
    """Q where the pump parabola crosses the system parabola."""
    Q = math.sqrt((H0 - H_static) / (a + K_sys))
    return Q, system_head(Q, H_static, K_sys)


def affinity(Q, H, P, n_ratio):
    """Similarity (affinity) laws for a speed change n2/n1."""
    return Q * n_ratio, H * n_ratio ** 2, P * n_ratio ** 3


def hydraulic_power(rho, Q, H):
    return rho * G * Q * H


def parallel_curve_Q(H, H0, a, n):
    """Flow of n identical pumps at head H (parabola H = H0 - a q^2 each)."""
    return n * math.sqrt(max(H0 - H, 0.0) / a)


def operating_point_parallel(H0, a, n, H_static, K_sys):
    Q = math.sqrt((H0 - H_static) / (a / n ** 2 + K_sys))
    return Q, system_head(Q, H_static, K_sys)


# --------------------------------------------------------------------- NPSH
def npsh_available(p_surface, rho, z_surface_above_pump, p_vapour, h_loss_suction):
    """NPSHa = (p_s - p_v)/(rho g) + z_s - h_loss, with z_s the level of the
    free surface above the pump suction centreline."""
    return (p_surface - p_vapour) / (rho * G) + z_surface_above_pump - h_loss_suction


def npsh_required(NPSHr_design, Q, Q_design, exp=2.0):
    return NPSHr_design * (Q / Q_design) ** exp


def vapour_pressure_fit(T_C, p_bar):
    """ln p = A - B/T fitted to a saturation table (Clausius-Clapeyron form)."""
    T = np.asarray(T_C, float) + 273.15
    A = np.vstack([np.ones_like(T), -1.0 / T]).T
    coef, *_ = np.linalg.lstsq(A, np.log(np.asarray(p_bar, float)), rcond=None)
    return float(coef[0]), float(coef[1])


def vapour_pressure(T_C, A, B):
    """Fitted saturation pressure, same unit as the fitted table (bar)."""
    return math.exp(A - B / (T_C + 273.15))


# --------------------------------------------------------------- water hammer
def wave_speed(K_w, rho, D, E, e):
    """a = sqrt(K/rho) / sqrt(1 + K D /(E e)): pressure wave speed in a
    thin-walled elastic pipe."""
    return math.sqrt(K_w / rho) / math.sqrt(1.0 + K_w * D / (E * e))


def joukowsky(rho, a, dv):
    return rho * a * dv


def critical_closure_time(L, a):
    """Round-trip time 2L/a of the pressure wave."""
    return 2.0 * L / a


# ------------------------------------------------------------ flow measurement
def orifice_flow(Cd, d, D, dp, rho):
    """Q = Cd A_o sqrt(2 dp /(rho (1 - beta^4)))."""
    beta = d / D
    return Cd * area_circle(d) * math.sqrt(2.0 * dp / (rho * (1.0 - beta ** 4)))


def orifice_d_power(beta):
    """d ln Q / d ln d at fixed D: Q ~ d^2 (1 - (d/D)^4)^(-1/2) => 2/(1 - beta^4)."""
    return 2.0 / (1.0 - beta ** 4)


def orifice_unc(dp_u, Cd_u, rho_u, d_u, beta=0.0):
    """Relative uncertainty of Q by root-sum-square of sensitivities; the
    diameter enters with the power 2/(1 - beta^4)."""
    return math.sqrt(Cd_u ** 2 + (orifice_d_power(beta) * d_u) ** 2 + (0.5 * dp_u) ** 2 + (0.5 * rho_u) ** 2)


# --------------------------------------------------------------------- coastdown
def hyp_flow_ratio(t, tau):
    return 1.0 / (1.0 + np.asarray(t, float) / tau)


def tau_from_inertia(I, omega0, P_shaft):
    return I * omega0 ** 2 / P_shaft


def inertia_for_tau(tau, omega0, P_shaft):
    return tau * P_shaft / omega0 ** 2


def time_to_ratio(ratio, tau):
    """t at which the hyperbolic coastdown reaches `ratio`: t = tau (1/ratio - 1)."""
    return tau * (1.0 / ratio - 1.0)


def disc_radius_for_inertia(I, rho, t_over_R):
    """Solid disc: I = (1/2) m R^2, m = rho pi R^2 t  =>  R = (2 I/(rho pi (t/R)))^(1/5)."""
    return (2.0 * I / (rho * math.pi * t_over_R)) ** 0.2


def disc_hoop_stress(rho, nu, omega, R):
    """Peak (centre) stress of a thin solid rotating disc: (3+nu)/8 rho w^2 R^2."""
    return (3.0 + nu) / 8.0 * rho * omega ** 2 * R ** 2


# --------------------------------------------------------------- level / drain
def torricelli_time(A_pool, A_pipe, h0, h1, K, g=G):
    """Time for the level to fall from h0 to h1 through a pipe of loss
    coefficient K (head h above the outlet):  dh/dt = -(a/A) sqrt(2 g h/(1+K))."""
    return A_pool / A_pipe * math.sqrt(2.0 * (1.0 + K) / g) * (math.sqrt(h0) - math.sqrt(h1))


def torricelli_flow(A_pipe, h, K, g=G):
    return A_pipe * math.sqrt(2.0 * g * h / (1.0 + K))


def siphon_crest_pressure(p_surface, rho, z_crest, v, K_up, g=G):
    """Absolute pressure at the crest of a siphon, z_crest above the free
    surface of the upstream pool, running full at speed v:
    p_c = p_s - rho g z - (1 + K_up) rho v^2/2."""
    return p_surface - rho * g * z_crest - (1.0 + K_up) * rho * v * v / 2.0


def max_crest_height(p_surface, p_vapour, rho, v, K_up, g=G):
    """z at which p_c = p_vapour: the largest crest a full siphon can have."""
    return (p_surface - p_vapour - (1.0 + K_up) * rho * v * v / 2.0) / (rho * g)


def air_orifice_mass_flow(p0, pb, T, A, Cd, gamma=1.4, R_air=287.05):
    """Isentropic flow of air through a small hole from upstream (p0, T) to
    back pressure pb; choked when pb/p0 < (2/(gamma+1))^(gamma/(gamma-1))."""
    rcrit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    r = max(pb / p0, rcrit)
    return (Cd * A * p0 * math.sqrt(2.0 * gamma / ((gamma - 1.0) * R_air * T))
            * math.sqrt(r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma))), r <= rcrit


# ------------------------------------------------------------------ evaporation
def rho_vapour(p_v, T_C):
    return p_v * M_WATER / (R_UNIV * (T_C + 273.15))


def evaporation_flux(h_air, rho_air, cp_air, Le, T_surf_C, p_v_surf, T_air_C, p_v_air_sat, RH):
    """Mass flux (kg/m2/s) by the heat-mass analogy h_m = h/(rho cp) Le^(-2/3)."""
    h_m = h_air / (rho_air * cp_air) * Le ** (-2.0 / 3.0)
    return h_m * (rho_vapour(p_v_surf, T_surf_C) - RH * rho_vapour(p_v_air_sat, T_air_C))


# --------------------------------------------------------------- stratification
def reduced_gravity(rho_hot, rho_cold):
    return G * (rho_cold - rho_hot) / rho_cold


def richardson(g_red, h, U):
    return g_red * h / (U * U)


def diffusion_time(L, alpha):
    return L * L / alpha


def plume_velocity(B, z, C):
    """Point-plume centreline speed scale w = C (B/z)^(1/3), B = g' Q buoyancy flux."""
    return C * (B / z) ** (1.0 / 3.0)


def buoyancy_flux(beta, P_W, rho, cp):
    """B = g beta P /(rho cp) (m4/s3)."""
    return G * beta * P_W / (rho * cp)


# ----------------------------------------------------------------------- N-16
def n16_birth_rate(n_O, sigma_cm2, phi):
    """Atoms of N-16 formed per cm3 of water per second."""
    return n_O * sigma_cm2 * phi


def oxygen_density(rho_g_cm3):
    """Oxygen atoms per cm3 of water (one per molecule; the 16O abundance
    is applied by the caller)."""
    return rho_g_cm3 * N_A / (M_WATER * 1000.0)


def decay_factor(lam, t):
    return math.exp(-lam * t)


def plug_flow_factor(lam, tau):
    return math.exp(-lam * tau)


def mixed_tank_factor(lam, tau):
    return 1.0 / (1.0 + lam * tau)


def tanks_in_series_factor(lam, tau, n):
    return (1.0 + lam * tau / n) ** (-n)


def semi_infinite_flux(S_per_cm3, mu_per_cm):
    """Uncollided photon fluence rate at the surface of a semi-infinite
    isotropic source medium: S/(2 mu)."""
    return S_per_cm3 / (2.0 * mu_per_cm)


# ----------------------------------------- IAPWS-IF97 region 4 (saturation)
def if97_psat_MPa(T_C, n):
    """IAPWS-IF97 region 4 forward saturation-pressure equation, p_s(T), from
    the ten coefficients n1..n10 that the book holds (ch21_water overlay)."""
    T = T_C + 273.15
    th = T + n[8] / (T - n[9])
    A = th * th + n[0] * th + n[1]
    B = n[2] * th * th + n[3] * th + n[4]
    C = n[5] * th * th + n[6] * th + n[7]
    return (2.0 * C / (-B + math.sqrt(B * B - 4.0 * A * C))) ** 4
