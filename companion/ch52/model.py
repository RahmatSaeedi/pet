"""Chapter 52 model: pure functions for electrical power systems (teaching level).

No function reads a file; inputs are arguments.  Units: SI, power in W or kW as
named, voltages line-to-line RMS unless the name says phase.
"""
from __future__ import annotations

import cmath
import math

import numpy as np

SQRT3 = math.sqrt(3.0)
RHO_W = 998.0
G = 9.81
CP_W = 4180.0


# ---- AC basics -----------------------------------------------------------
def rms_numeric(f, T: float, n: int = 20000) -> float:
    """Root mean square of a periodic function by the midpoint rule."""
    t = (np.arange(n) + 0.5) * T / n
    return float(math.sqrt(np.mean(f(t) ** 2)))


def impedance_rl(R: float, L: float, f: float) -> complex:
    return complex(R, 2 * math.pi * f * L)


def impedance_rc(R: float, C: float, f: float) -> complex:
    return complex(R, -1.0 / (2 * math.pi * f * C))


def complex_power(V: complex, I: complex) -> complex:
    """S = V I* with RMS phasors."""
    return V * I.conjugate()


def pf_correction_kvar(P_kW: float, pf1: float, pf2: float) -> float:
    return P_kW * (math.tan(math.acos(pf1)) - math.tan(math.acos(pf2)))


# ---- three phase ---------------------------------------------------------
def line_current(P_W: float, VL: float, pf: float) -> float:
    return P_W / (SQRT3 * VL * pf)


def neutral_current(Ia: complex, Ib: complex, Ic: complex) -> complex:
    return Ia + Ib + Ic


def three_phase_power_samples(Vm: float, Im: float, phi: float, n: int = 12):
    """Instantaneous power of each phase and the sum, over one cycle."""
    th = np.linspace(0, 2 * math.pi, n, endpoint=False)
    p = []
    for k in range(3):
        sh = -2 * math.pi * k / 3
        p.append(Vm * np.cos(th + sh) * Im * np.cos(th + sh - phi))
    return th, p[0], p[1], p[2], p[0] + p[1] + p[2]


# ---- per unit ------------------------------------------------------------
def bases(S_base_VA: float, V_base_LL: float):
    I_b = S_base_VA / (SQRT3 * V_base_LL)
    Z_b = V_base_LL ** 2 / S_base_VA
    return I_b, Z_b


def pu_change_base(z_pu: float, S_old: float, S_new: float, V_old: float, V_new: float) -> float:
    return z_pu * (S_new / S_old) * (V_old / V_new) ** 2


# ---- transformer ---------------------------------------------------------
def tr_rated_current(S_kVA: float, V_LL: float) -> float:
    return S_kVA * 1e3 / (SQRT3 * V_LL)


def tr_r_x(u_k: float, Pk_kW: float, S_kVA: float):
    u_r = Pk_kW / S_kVA
    u_x = math.sqrt(u_k ** 2 - u_r ** 2)
    return u_r, u_x


def tr_regulation(u_r: float, u_x: float, loading: float, pf: float) -> float:
    """Approximate voltage drop fraction at a lagging power factor."""
    s = math.sqrt(1 - pf ** 2)
    return loading * (u_r * pf + u_x * s)


def tr_regulation_exact(u_r: float, u_x: float, loading: float, pf: float) -> float:
    """Exact: |1 - Z I| of a series impedance on a unit source (pu)."""
    z = complex(u_r, u_x)
    i = loading * complex(pf, -math.sqrt(1 - pf ** 2))
    v = 1 - z * i
    return 1 - abs(v)


def tr_efficiency(S_kVA, P0, Pk, loading, pf):
    out = loading * S_kVA * pf
    return out / (out + P0 + loading ** 2 * Pk)


# ---- protection ----------------------------------------------------------
def iec_inverse_time(I_over_Is: float, tms: float, a: float = 0.14, b: float = 0.02) -> float:
    if I_over_Is <= 1:
        return math.inf
    return tms * a / (I_over_Is ** b - 1.0)


# ---- load list -----------------------------------------------------------
def pump_motor_kW(Q_m3h: float, H_m: float, eta_pump: float, eta_motor: float):
    Q = Q_m3h / 3600.0
    hyd = RHO_W * G * Q * H_m
    shaft = hyd / eta_pump
    return hyd / 1e3, shaft / 1e3, shaft / eta_motor / 1e3


def decay_pump_flow_m3h(P_decay_kW: float, dT: float) -> float:
    return P_decay_kW * 1e3 / (RHO_W * CP_W * dT) * 3600.0


def load_totals(loads: list[dict], only_cls=None):
    """Return (P_kW, Q_kvar, S_kVA) with demand factors, complex sum."""
    S = 0j
    for L in loads:
        if only_cls is not None and L["cls"] not in only_cls:
            continue
        P = L["P_kW"] * L["df"]
        Q = P * math.tan(math.acos(L["pf"]))
        S += complex(P, Q)
    return S.real, S.imag, abs(S)


# ---- cable ---------------------------------------------------------------
def rho_cu(T_C: float, rho20: float = 0.0172, alpha: float = 0.00393) -> float:
    return rho20 * (1 + alpha * (T_C - 20.0))


def cable_R_per_km(S_mm2: float, T_C: float, rho20=0.0172, alpha=0.00393) -> float:
    return rho_cu(T_C, rho20, alpha) / S_mm2 * 1000.0


def voltage_drop_pct(I: float, L_km: float, R_km: float, X_km: float, pf: float, VL: float) -> float:
    s = math.sqrt(1 - pf ** 2)
    dv = SQRT3 * I * L_km * (R_km * pf + X_km * s)
    return 100.0 * dv / VL


def ampacity(S_mm2: float, T_max: float, T_amb: float, R_th: float, rho20=0.0172, alpha=0.00393, n_cond=3):
    """I at which n_cond conductors' I^2 R heating balances a thermal resistance R_th (K m / W)
    per metre of cable, with R evaluated at T_max."""
    r = cable_R_per_km(S_mm2, T_max, rho20, alpha) / 1000.0  # ohm/m per conductor
    return math.sqrt((T_max - T_amb) / (n_cond * r * R_th))


def withstand_k(theta_i, theta_f, beta, c_vol, rho20):
    """k in I^2 t = k^2 S^2 from adiabatic heating (A s^0.5 / mm^2)."""
    k2 = c_vol * (beta + 20.0) / rho20 * math.log((theta_f + beta) / (theta_i + beta))
    return math.sqrt(k2) / 1e6


# ---- short circuit ---------------------------------------------------------
def sc_impedance_pu(S_base, S_sc_source, XR_source, S_tr, u_k, u_r):
    """Series source + transformer in per unit on S_base. Returns complex pu."""
    zs = S_base / S_sc_source
    angs = math.atan(XR_source)
    z_src = complex(zs * math.cos(angs), zs * math.sin(angs))
    k = S_base / S_tr
    z_tr = complex(u_r * k, math.sqrt(u_k ** 2 - u_r ** 2) * k)
    return z_src + z_tr


def peak_factor(R_over_X: float) -> float:
    """kappa = 1 + exp(-pi R/X) (half-cycle peak of the DC offset form)."""
    return 1.0 + math.exp(-math.pi * R_over_X)


def sc_current_kA(z_pu: complex, S_base: float, V_LL: float, c: float = 1.0) -> float:
    I_b, _ = bases(S_base, V_LL)
    return c * I_b / abs(z_pu) / 1e3


def sc_transient_numeric(Vm, R, L, f, phi_v, t_end=0.04, n=40001):
    """Current after closing on an R-L circuit: numeric integration of L di/dt + R i = v."""
    w = 2 * math.pi * f
    t = np.linspace(0, t_end, n)
    dt = t[1] - t[0]
    i = np.zeros(n)
    for k in range(n - 1):
        def d(tt, ii):
            return (Vm * math.sin(w * tt + phi_v) - R * ii) / L
        k1 = d(t[k], i[k]); k2 = d(t[k] + dt / 2, i[k] + dt / 2 * k1)
        k3 = d(t[k] + dt / 2, i[k] + dt / 2 * k2); k4 = d(t[k] + dt, i[k] + dt * k3)
        i[k + 1] = i[k] + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return t, i


# ---- earthing / lightning --------------------------------------------------
def hemisphere_R(rho: float, r: float) -> float:
    return rho / (2 * math.pi * r)


def rod_R(rho: float, L: float, a: float) -> float:
    return rho / (2 * math.pi * L) * (math.log(4 * L / a) - 1.0)


def hemisphere_potential(rho, I, r):
    return rho * I / (2 * math.pi * r)


def touch_step(rho, I, r_el, d_touch, d_step):
    """Surface potentials of a hemispherical electrode: touch at distance d from the electrode, step across ds."""
    Vg = hemisphere_potential(rho, I, r_el)
    Vd = hemisphere_potential(rho, I, d_touch)
    Vs = hemisphere_potential(rho, I, d_touch) - hemisphere_potential(rho, I, d_touch + d_step)
    return Vg, Vg - Vd, Vs


def lightning_inductive_V(I_kA, rise_us, L_uH_m, length_m):
    return L_uH_m * 1e-6 * length_m * I_kA * 1e3 / (rise_us * 1e-6)


# ---- diesel ---------------------------------------------------------------
def choose_size(S_required_kVA: float, sizes):
    for s in sizes:
        if s >= S_required_kVA:
            return s
    return None


def motor_start_kVA(P_kW, eta, pf, lr_multiple):
    S_run = P_kW / (eta * pf)
    return lr_multiple * S_run


def dip_at_gen(S_start_kVA, S_gen_kVA, Xd2):
    """Voltage dip fraction when a start load S_start is added to a generator with short-circuit power S_g/Xd''."""
    S_sc = S_gen_kVA / Xd2
    return S_start_kVA / (S_start_kVA + S_sc)


def freq_rate(dP_pu: float, H: float, f0: float = 50.0):
    """Initial df/dt in Hz/s after a load step dP (pu of rating): swing equation."""
    return -dP_pu * f0 / (2 * H)


# ---- UPS and batteries -------------------------------------------------------
def ups_efficiency(x, p0=0.02, a=0.04, k=0.04):
    """Output/input with losses p0 + a x + k x^2 (per unit of rating)."""
    return x / (x + p0 + a * x + k * x ** 2)


def peukert_time_h(C_H_Ah, I_A, H=10.0, k=1.2):
    return H * (C_H_Ah / (I_A * H)) ** k


def peukert_capacity_Ah(I_A, t_h, H=10.0, k=1.2):
    """Rated (H-hour) capacity needed to deliver I for t hours."""
    return I_A * H * (t_h / H) ** (1.0 / k)


def battery_const_power_current(P_W, V_end):
    return P_W / V_end


def sections_capacity(duty: list[tuple[float, float]], H=10.0, k=1.2):
    """Duty cycle [(current A, duration h), ...] as constant steps.  Sum of the capacity increments
    each section adds, by the rated-capacity form F(I,t) = I H (t/H)^(1/k), applied to the cumulative
    time (sections method with the Peukert capacity factor)."""
    total = 0.0
    t_cum = 0.0
    I_prev = 0.0
    parts = []
    for I, d in duty:
        t_cum += d
        # Section j: all steps up to j, lasting t_cum - t_start_j; increment (I_j - I_{j-1})
        parts.append((I - I_prev, t_cum))
        I_prev = I
    # Capacity needed at the end of section s: sum_{j<=s} (I_j - I_{j-1}) * K(t_s - t_{j-1}) ; K(t) = H (t/H)^(1/k)
    best = []
    starts = [0.0]
    for I, d in duty:
        starts.append(starts[-1] + d)
    for s in range(len(duty)):
        t_s = starts[s + 1]
        tot = 0.0
        I_prev = 0.0
        for j in range(s + 1):
            Ij = duty[j][0]
            tot += (Ij - I_prev) * H * ((t_s - starts[j]) / H) ** (1.0 / k)
            I_prev = Ij
        best.append(tot)
    return max(best), best


def battery_design(C_net, aging, temp, margin):
    return C_net * aging * temp * margin


# ---- harmonics ---------------------------------------------------------------
def six_pulse_current(theta, I_dc=1.0, alpha=0.0):
    """Ideal six-pulse line current: +-I_dc for 120 degrees each half cycle (square wave with 60 degree zeros)."""
    th = np.mod(theta, 2 * math.pi)
    out = np.zeros_like(th)
    out[(th >= math.pi / 6) & (th < 5 * math.pi / 6)] = I_dc
    out[(th >= 7 * math.pi / 6) & (th < 11 * math.pi / 6)] = -I_dc
    return out


def fourier_coeffs(f, n_max=49, n=20000):
    th = (np.arange(n) + 0.5) * 2 * math.pi / n
    y = f(th)
    res = {}
    for h in range(1, n_max + 1):
        a = 2.0 / n * np.sum(y * np.cos(h * th))
        b = 2.0 / n * np.sum(y * np.sin(h * th))
        res[h] = math.hypot(a, b)
    return res


def six_pulse_exact(h, I_dc=1.0):
    """Analytic RMS-free amplitude of harmonic h: (4/(pi h)) I_dc sin(h pi/3)... peak of order h."""
    return 4.0 / (math.pi * h) * I_dc * math.sin(h * math.pi / 3.0) * math.sin(h * math.pi / 2.0)


def thd(amps: dict, fund=1):
    num = math.sqrt(sum(v ** 2 for h, v in amps.items() if h != fund))
    return num / amps[fund]


def twelve_pulse_current(theta, I_dc=1.0):
    """Two six-pulse bridges, one behind a star-star and one behind a delta-star transformer.

    The delta-bridge current seen on the common primary is (i_a - i_b)/sqrt(3) with the two
    phase currents taken 120 degrees apart; the 30 degree shift is built in by the choice of
    time origin.  Equal sharing.
    """
    P = math.pi
    def i_a(x):
        return six_pulse_current(x, I_dc)
    i2 = (i_a(theta + P / 6) - i_a(theta + P / 6 + 2 * P / 3)) / math.sqrt(3.0)
    return 0.5 * (i_a(theta) + i2)


def voltage_distortion(amps_pu_of_load_I: dict, I_load_A: float, X_sc_ohm: float, V_phase: float):
    """Harmonic voltage at the PCC: V_h = h X_sc I_h with X_sc at fundamental, inductive source."""
    out = {}
    for h, a in amps_pu_of_load_I.items():
        if h == 1:
            continue
        out[h] = h * X_sc_ohm * a * I_load_A  # RMS, the load current is RMS
    return out


# ---- power quality ------------------------------------------------------------
def dip_pcc(S_load_kVA, S_sc_kVA):
    return S_load_kVA / (S_load_kVA + S_sc_kVA)


def dc_link_ridethrough(C_F, V0, Vmin, P_W):
    E = 0.5 * C_F * (V0 ** 2 - Vmin ** 2)
    return E / P_W


# ---- reliability ------------------------------------------------------------------
def availability(mtbf_h, mttr_h):
    return mtbf_h / (mtbf_h + mttr_h)


def parallel_unavail(qs):
    out = 1.0
    for q in qs:
        out *= q
    return out


def beta_parallel_2(q, beta):
    """Beta-factor model, two redundant trains each of unavailability q."""
    return (beta * q) + ((1 - beta) * q) ** 2


def markov_steady_state(Q):
    """Stationary distribution of a CTMC with generator matrix Q (rows sum to 0)."""
    n = Q.shape[0]
    A = np.vstack([Q.T, np.ones(n)])
    b = np.zeros(n + 1); b[-1] = 1.0
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    return sol


def markov_transient(Q, p0, t):
    from scipy.linalg import expm
    return p0 @ expm(Q * t)


def standby_unavail_exact(lam, T):
    """Mean unavailability of a periodically tested standby: 1 - (1 - exp(-lam T)) / (lam T)."""
    x = lam * T
    return 1.0 + math.expm1(-x) / x


def blackout_prob_given_loop(q_start, lam_run, T_mission, tau_rec, n_dg=1, beta=0.0):
    """Probability that no AC supply exists at the end of a mission after loss of off-site power.

    Off-site recovery is exponential with mean tau_rec; one diesel fails to start with probability
    q_start, else runs and fails at rate lam_run.  Closed form for ONE diesel:
        P = P(off-site not yet back at T) * P(diesel not available at T | ...)
    with independence of the diesel and the grid recovery.
    """
    p_grid_down = math.exp(-T_mission / tau_rec)
    p_dg_down = q_start + (1 - q_start) * (1 - math.exp(-lam_run * T_mission))
    if n_dg == 1:
        return p_grid_down * p_dg_down
    q1 = p_dg_down
    p_dg_all_down = beta * q1 + ((1 - beta) * q1) ** n_dg
    return p_grid_down * p_dg_all_down


def blackout_markov(q_start, lam_run, mu_rec, T, mu_rep=0.0):
    """Five-state check of blackout_prob_given_loop for ONE diesel.

    States: 0 grid down, diesel running (not yet failed); 1 grid down, diesel failed (blackout);
            2 grid back (absorbing 'safe').  Start: with prob q_start in state 1, else state 0.
    """
    Q = np.array([[-(lam_run + mu_rec), lam_run, mu_rec],
                  [0.0, -mu_rec, mu_rec],
                  [0.0, 0.0, 0.0]])
    p0 = np.array([1 - q_start, q_start, 0.0])
    pT = markov_transient(Q, p0, T)
    return pT[1]


def exp_cdf_survival(rate, t):
    return math.exp(-rate * t)


# ---- shedding -----------------------------------------------------------------------
def shed_to_fit(loads: list[dict], cap_kW: float):
    """Shed whole loads from the lowest class upward until demand fits cap; return kept, shed."""
    order = sorted(loads, key=lambda L: (-L["cls"], -L["P_kW"] * L["df"]))
    kept = list(loads)
    shed = []
    total = sum(L["P_kW"] * L["df"] for L in kept)
    for L in order:
        if total <= cap_kW:
            break
        kept.remove(L); shed.append(L)
        total -= L["P_kW"] * L["df"]
    return kept, shed, total


# ---- timeline ----------------------------------------------------------------------------
def energy_kWh(P_kW, t_h):
    return P_kW * t_h


def tr_nminus1_loading(S_demand_kVA, S_unit_kVA, n_units):
    return S_demand_kVA / (S_unit_kVA * (n_units - 1))


