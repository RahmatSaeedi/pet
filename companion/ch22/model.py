"""Chapter 22 model: decay heat, pool heat-up, coastdown, buoyancy, flow
reversal, natural circulation and the loss-of-flow teaching transient.

Pure functions and small classes only (tests import them through
homayoun.chapters.load(22, "model")). Programs read the inputs from the
register in common.py. SI units unless a name says otherwise.

Decay heat by summation (lessons c): the fission-product network is built
from data/nuclear.d/ch22.yml (`decay_heat_library`, ENDF/B-VIII.0 decay and
fission-yield sublibraries). N' = A N + F y; heat = sum lam_i E_i N_i.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import integrate, optimize, sparse
from scipy.sparse import linalg as splinalg

MEV = 1.602176634e-13            # J per MeV (CODATA 2018 exact e)
T_INF = 1.0e13                   # s, "infinite operation" (ANS-5.1 convention)
G = 9.80665                      # m/s2, standard gravity (CGPM)


# =========================================================== decay heat
def daughter_za(za: int, rtyp: float) -> tuple[int, bool]:
    """Daughter ZA of one ENDF decay mode (RTYP digits applied in order:
    1 beta-, 2 EC/beta+, 3 IT, 4 alpha, 5 neutron, 7 proton; 6 SF removes
    the nuclide from the network). Returns (ZA, kept)."""
    Z, A = za // 1000, za % 1000
    digits = f"{rtyp:.6f}".rstrip("0").rstrip(".").replace(".", "")
    for c in digits:
        c = int(c)
        if c == 1:
            Z += 1
        elif c == 2:
            Z -= 1
        elif c == 3:
            pass
        elif c == 4:
            Z, A = Z - 2, A - 4
        elif c == 5:
            A -= 1
        elif c == 7:
            Z, A = Z - 1, A - 1
        else:
            return 0, False
    return Z * 1000 + A, True


@dataclass
class Network:
    """Radioactive fission-product (and U-239/Np-239) network."""
    names: list
    lam: np.ndarray            # 1/s
    e_lp: np.ndarray           # MeV per decay, light particles (beta)
    e_em: np.ndarray           # MeV per decay, photons
    e_hp: np.ndarray           # MeV per decay, heavy particles
    A: sparse.csc_matrix       # decay matrix, 1/s
    y: dict                    # fissioning nuclide -> independent yields
    dy: dict                   # 1-sigma of the yields
    stable_yield: dict = field(default_factory=dict)

    @property
    def e_tot(self) -> np.ndarray:
        return self.e_lp + self.e_em + self.e_hp

    def index(self, name: str) -> int:
        return self.names.index(name)

    def yields(self, mix: dict) -> np.ndarray:
        """Yield vector per fission of a fission mixture {nuclide: share}."""
        s = sum(mix.values())
        return sum(w / s * self.y[k] for k, w in mix.items())

    def heat(self, N: np.ndarray) -> tuple[float, float, float]:
        """(beta, gamma, total) decay power in MeV/s for atom numbers N."""
        r = self.lam * N
        b = float(r @ self.e_lp)
        g = float(r @ self.e_em)
        return b, g, float(r @ self.e_tot)


def build_network(table: str, fiss_cols=("U-235", "Pu-239", "Pu-241",
                                         "U-238")) -> Network:
    """Parse the CSV block of `decay_heat_library` into a Network. Stable
    nuclides are sinks (left out); daughters missing from the table are
    sinks too."""
    rows = [ln.split(",") for ln in table.strip().splitlines()]
    rad, za_map = [], {}
    stable_y = {k: 0.0 for k in fiss_cols}
    for r in rows:
        T = float(r[3])
        key = (int(r[1]), int(r[2]))
        if T > 0:
            za_map[key] = len(rad)
            rad.append(r)
        else:
            for j, k in enumerate(fiss_cols):
                stable_y[k] += float(r[8 + 2 * j])
    n = len(rad)
    lam = np.array([math.log(2) / float(r[3]) for r in rad])
    e = np.array([[float(r[4]), float(r[5]), float(r[6])] for r in rad]) / 1e3
    I, J, V = [], [], []
    for i, r in enumerate(rad):
        I.append(i); J.append(i); V.append(-lam[i])
        if not r[7]:
            continue
        for m in r[7].split(";"):
            rtyp, rfs, br = m.split(":")
            dza, kept = daughter_za(int(r[1]), float(rtyp))
            if not kept:
                continue
            k = za_map.get((dza, int(rfs)))
            if k is None:
                continue
            I.append(k); J.append(i); V.append(float(br) * lam[i])
    A = sparse.csc_matrix((V, (I, J)), shape=(n, n))
    y = {k: np.array([float(r[8 + 2 * j]) for r in rad]) for j, k in enumerate(fiss_cols)}
    dy = {k: np.array([float(r[9 + 2 * j]) for r in rad]) for j, k in enumerate(fiss_cols)}
    return Network([r[0] for r in rad], lam, e[:, 0], e[:, 1], e[:, 2], A,
                   y, dy, stable_y)


def _ode(net: Network, N0, t_span, t_eval, source=None, rtol=1e-9):
    """Integrate N' = A N + source (source constant, atoms/s) with a stiff
    BDF method and the exact sparse Jacobian."""
    A = net.A
    s = np.zeros(A.shape[0]) if source is None else source

    def f(t, N):
        return A @ N + s

    sol = integrate.solve_ivp(f, t_span, N0, method="BDF", jac=A,
                              t_eval=t_eval, rtol=rtol, atol=1e-30,
                              first_step=1e-6)
    if sol.status < 0:
        raise RuntimeError(sol.message)
    return sol.y


def pulse_heat(net: Network, mix: dict, t: np.ndarray) -> np.ndarray:
    """Fission-pulse decay power f(t) (MeV/s per fission), columns beta,
    gamma, total, at times t > 0 (s) after one fission of the mixture."""
    t = np.asarray(t, float)
    N = _ode(net, net.yields(mix), (0.0, float(t[-1])), t)
    return np.array([net.heat(N[:, j]) for j in range(len(t))])


def steady_inventory(net: Network, mix: dict, F: float = 1.0) -> np.ndarray:
    """Equilibrium atoms after infinite operation at F fissions/s:
    A N + F y = 0."""
    return splinalg.spsolve(net.A.tocsc(), -F * net.yields(mix))


def history_inventory(net: Network, mix: dict, segments) -> np.ndarray:
    """Atoms after a piecewise-constant history [(duration s, F fissions/s),
    ...] starting from zero."""
    N = np.zeros(net.A.shape[0])
    y = net.yields(mix)
    for dur, F in segments:
        if dur <= 0:
            continue
        N = _ode(net, N, (0.0, dur), [dur], source=F * y)[:, -1]
    return N


def cooling_heat(net: Network, N0: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Decay power (beta, gamma, total; MeV/s) at cooling times t >= 0 of
    an inventory N0 (no more fissions)."""
    t = np.asarray(t, float)
    out = []
    if t[0] == 0.0:
        out.append(net.heat(N0))
        tt = t[1:]
    else:
        tt = t
    if len(tt):
        N = _ode(net, N0, (0.0, float(tt[-1])), tt)
        out += [net.heat(N[:, j]) for j in range(len(tt))]
    return np.array(out)


def adjoint_weights(net: Network, t_c: float, T: float) -> np.ndarray:
    """Importance of one unit of independent yield of each nuclide for the
    decay power (MeV/s per fission/s) at cooling time t_c after operation
    for T at a constant fission rate: v with P = F v . y. Two adjoint
    integrations with A^T: u(t_c) = e^{A^T t_c} (lam E), then
    v = integral_0^T e^{A^T s} u ds."""
    At = net.A.T.tocsc()
    u0 = net.lam * net.e_tot

    def ode(y0, span, src):
        f = lambda t, y: At @ y + src          # noqa: E731
        sol = integrate.solve_ivp(f, span, y0, method="BDF", jac=At,
                                  t_eval=[span[1]], rtol=1e-8, atol=1e-12)
        return sol.y[:, -1]

    u = ode(u0, (0.0, t_c), np.zeros_like(u0)) if t_c > 0 else u0
    return ode(np.zeros_like(u0), (0.0, T), u)


def contributors(net: Network, N: np.ndarray, top: int = 8):
    """Largest single-nuclide decay powers of inventory N (name, share)."""
    p = net.lam * N * net.e_tot
    s = p.sum()
    k = np.argsort(p)[::-1][:top]
    return [(net.names[i], float(p[i] / s)) for i in k]


def total_decay_energy(net: Network, mix: dict) -> tuple[float, float, float]:
    """Decay energy released after one fission, summed over all time
    (MeV): E^T Lambda (-A)^-1 y; columns beta, gamma, total."""
    x = splinalg.spsolve(net.A.tocsc(), -net.yields(mix))
    r = net.lam * x
    return float(r @ net.e_lp), float(r @ net.e_em), float(r @ net.e_tot)


# ---------------------------------------------------------------- Way-Wigner
def way_wigner_pulse(t, a: float = 2.66, n: float = 1.2):
    """Way-Wigner pulse law f(t) = a t^-n (MeV/s per fission, t in s);
    a = 1.26 beta + 1.40 gamma (Way and Wigner 1948)."""
    return a * np.asarray(t, float) ** (-n)


def way_wigner_ratio(t, T, c: float = 0.0622):
    """P/P0 = c [t^-0.2 - (t+T)^-0.2] after operation for T s at constant
    power (textbook integrated form; c = 0.0622)."""
    t = np.asarray(t, float)
    return c * (t ** -0.2 - (t + T) ** -0.2)


def way_wigner_energy(t, T, c: float = 0.0622, P0: float = 1.0):
    """Decay energy released from shutdown to t (J per W of P0):
    integral of c[s^-0.2 - (s+T)^-0.2] ds = 1.25 c [t^0.8 - (t+T)^0.8 +
    T^0.8]."""
    t = np.asarray(t, float)
    return P0 * 1.25 * c * (t ** 0.8 - (t + T) ** 0.8 + T ** 0.8)


# ------------------------------------------------------- exponential sums
def fit_exponentials(t: np.ndarray, f: np.ndarray, lam: np.ndarray,
                     rel: bool = True) -> np.ndarray:
    """Non-negative least-squares amplitudes alpha_k (MeV/s per fission) of
    f(t) = sum alpha_k exp(-lam_k t) on the points t; with rel=True each
    point is weighted by 1/f (relative residuals)."""
    M = np.exp(-np.outer(t, lam))
    w = 1.0 / f if rel else np.ones_like(f)
    a, _ = optimize.nnls(M * w[:, None], f * w, maxiter=50 * len(lam))
    return a


def exp_pulse(t, alpha, lam):
    t = np.asarray(t, float)
    return np.exp(-np.outer(t, lam)) @ alpha


def exp_history_ratio(t, T, alpha, lam, Q: float):
    """P/P0 after operation for T at constant power, from the exponential
    pulse form: (1/Q) sum (alpha/lam) (1 - e^{-lam T}) e^{-lam t}."""
    t = np.asarray(t, float)
    w = alpha / lam * (1.0 - np.exp(-lam * T))
    return np.exp(-np.outer(t, lam)) @ w / Q


def exp_history(t, segments, alpha, lam, Q: float):
    """P/P0 at cooling times t after a piecewise-constant history
    [(duration s, power fraction), ...] in time order, the last segment
    ending at shutdown (t = 0): superposition of the exponential pulse form,
    (1/Q) sum_k (alpha_k/lam_k) sum_s p_s e^{-lam_k(t+d_s)}
    (1 - e^{-lam_k D_s}),
    d_s = time from the end of segment s to shutdown."""
    t = np.asarray(t, float)
    w = np.zeros_like(lam)
    d = 0.0
    for dur, p in reversed(segments):
        w += p * alpha / lam * np.exp(-lam * d) * (1.0 - np.exp(-lam * dur))
        d += dur
    return np.exp(-np.outer(t, lam)) @ w / Q


# --------------------------------------------------------------- actinides
def u239_np239_power(t, T, R, lam1, lam2, E1, E2, Q):
    """Decay power ratio of U-239 and Np-239 (two-member chain) after
    operation for T at constant fission rate with R U-239 atoms per fission
    (E in MeV per decay, Q MeV per fission). Returns (U-239, Np-239)."""
    t = np.asarray(t, float)
    a1 = R * (1.0 - np.exp(-lam1 * T))                  # lam1 N1(T) per fission
    # lam2 N2(T) per fission for a constant source (Bateman with source)
    a2 = R * (1.0 - (lam2 * np.exp(-lam1 * T) - lam1 * np.exp(-lam2 * T))
              / (lam2 - lam1))
    p1 = a1 * np.exp(-lam1 * t)
    p2 = a2 * np.exp(-lam2 * t) + a1 * lam2 / (lam2 - lam1) * (
        np.exp(-lam1 * t) - np.exp(-lam2 * t))
    return p1 * E1 / Q, p2 * E2 / Q


# ==================================================== pool and storage
def pool_heatup(t, P_of_t, M: float, cp: float, T0: float, loss=None):
    """Lumped pool: M cp dT/dt = P(t) - loss(T). Returns T at times t."""
    t = np.asarray(t, float)
    loss = loss or (lambda T: 0.0)
    sol = integrate.solve_ivp(lambda s, y: [(P_of_t(s) - loss(y[0])) / (M * cp)],
                              (0.0, float(t[-1])), [T0], t_eval=t,
                              rtol=1e-9, atol=1e-9, method="LSODA")
    return sol.y[0]


def time_to_temperature(dT: float, M: float, cp: float, E_of_t, t_hi: float):
    """Time when the released energy E(t) (J) reaches M cp dT (adiabatic)."""
    need = M * cp * dT
    if E_of_t(t_hi) < need:
        return math.inf
    return optimize.brentq(lambda s: E_of_t(s) - need, 1e-6, t_hi, xtol=1e-6)


def t_sat_depth(depth_m: float, rho: float, p_surface_Pa: float, tsat_of_p):
    """Saturation temperature at a depth below an open pool surface."""
    return tsat_of_p(p_surface_Pa + rho * G * depth_m)


# ============================================================== coastdown
def coastdown_hyperbolic(t, tau):
    """Pump speed (and flow) ratio after loss of power with torque ~ w^2:
    I dw/dt = -T0 (w/w0)^2  =>  w/w0 = 1/(1 + t/tau), tau = I w0 / T0."""
    return 1.0 / (1.0 + np.asarray(t, float) / tau)


def coastdown_exponential(t, tau):
    return np.exp(-np.asarray(t, float) / tau)


def flywheel_tau(I: float, omega0: float, P_shaft: float) -> float:
    """tau = I w0 / T0 = I w0^2 / P_shaft (torque T0 = P_shaft / w0)."""
    return I * omega0 ** 2 / P_shaft


def coasted_volume(tau: float, t: float, kind: str = "hyp") -> float:
    """Integral of the flow ratio from 0 to t (s): volume in units of
    nominal flow x seconds."""
    if kind == "hyp":
        return tau * math.log(1.0 + t / tau)
    return tau * (1.0 - math.exp(-t / tau))


# ============================================ hydraulics (low-flow laws;
# the nominal values come by name from the Ch 20/21 hand-overs, common.py)
def rect_channel(width: float, gap: float) -> dict:
    A = width * gap
    P = 2 * (width + gap)
    return dict(A=A, Dh=4 * A / P, aspect=gap / width)


def f_laminar_rect(Re: float, aspect: float) -> float:
    """Darcy friction factor of laminar flow in a rectangular duct:
    f Re = 96 (1 - 1.3553a + 1.9467a^2 - 1.7012a^3 + 0.9564a^4 - 0.2537a^5)
    (Shah and London 1978; Darcy = 4 x Fanning)."""
    a = aspect
    fre = 96.0 * (1 - 1.3553 * a + 1.9467 * a ** 2 - 1.7012 * a ** 3 +
                  0.9564 * a ** 4 - 0.2537 * a ** 5)
    return fre / Re


def f_blasius(Re: float) -> float:
    """Darcy friction factor of smooth turbulent flow, 0.316 Re^-0.25."""
    return 0.316 * Re ** -0.25


def f_darcy(Re: float, aspect: float, Re_lam: float = 2300.0,
            Re_turb: float = 4000.0) -> float:
    """Laminar below Re_lam, Blasius above Re_turb, linear blend between
    (a teaching interpolation; the real transition is not a law)."""
    Re = max(abs(Re), 1e-9)
    if Re <= Re_lam:
        return f_laminar_rect(Re, aspect)
    if Re >= Re_turb:
        return f_blasius(Re)
    x = (Re - Re_lam) / (Re_turb - Re_lam)
    return (1 - x) * f_laminar_rect(Re_lam, aspect) + x * f_blasius(Re_turb)


def dittus_boelter(Re: float, Pr: float) -> float:
    """Nu = 0.023 Re^0.8 Pr^0.4 (heating), the correlation of Ch 13 A-241."""
    return 0.023 * Re ** 0.8 * Pr ** 0.4


def nu_laminar_plates(heated_sides: int = 2) -> float:
    """Fully developed laminar Nusselt number between parallel plates with
    uniform heat flux: 8.235 (both sides heated), 5.385 (one side)."""
    return 8.235 if heated_sides == 2 else 5.385


# ============================================================== buoyancy
def buoyancy_head(rho_cold: float, rho_hot_mean: float, H: float) -> float:
    """Buoyancy pressure (Pa) of a hot column of height H against a cold
    one: g (rho_c - rho_h) H."""
    return G * (rho_cold - rho_hot_mean) * H


def nc_flow_turbulent(P: float, beta: float, rho: float, cp: float,
                      H: float, K_over_A2: float) -> float:
    """Natural-circulation mass flow (kg/s) of a loop where all resistance
    is quadratic: g rho beta (P/(W cp)) H_eff = K W^2 / (2 rho A^2)
    => W = (2 g rho^2 beta H P / (cp K/A^2))^(1/3). H_eff is the
    height between the thermal centres (here H)."""
    return (2.0 * G * rho ** 2 * beta * H * P / (cp * K_over_A2)) ** (1.0 / 3.0)


def nc_flow_laminar(P: float, beta: float, rho: float, cp: float, H: float,
                    R_lin: float) -> float:
    """Natural-circulation mass flow when the resistance is linear,
    dp = R_lin W (laminar friction): g rho beta P H/(W cp) = R_lin W
    => W = sqrt(g rho beta H P / (cp R_lin))."""
    return math.sqrt(G * rho * beta * H * P / (cp * R_lin))


def nc_solve(P: float, dp_resist, buoy, W_hi: float) -> float:
    """General balance: find W > 0 with buoy(W) = dp_resist(W)."""
    g = lambda W: buoy(W) - dp_resist(W)      # noqa: E731
    lo = 1e-9
    if g(lo) <= 0:
        return 0.0
    return optimize.brentq(g, lo, W_hi, xtol=1e-12, rtol=1e-12)


# ================================================ loss-of-flow teaching model
@dataclass
class LofModel:
    """Point kinetics (Chapter 12's matrix, passed in as `pk_matrix` with
    its kinetics set `kin`) + two-node core (Ch 13 constants) + decay-heat
    groups + U-239/Np-239 + core-flow momentum with buoyancy (this
    chapter). All callables are pure functions of their arguments."""
    pk_matrix: object          # (rho, kin) -> (m+1)x(m+1) matrix
    kin: object
    P_init: float              # total thermal power at t = 0, W
    Cf: float
    Cc: float
    area: float                # heated area, m2
    R_cond: float              # conduction resistance (K/W)
    fd: float                  # direct share to the coolant
    af: float                  # 1/K
    ac: float                  # 1/K
    Tin: float                 # forced-flow inlet and pool temperature, C
    W0: float                  # kg/s
    LA: float                  # L/A of the core path, 1/m
    dp_drive0: float           # pump-driven pressure at t = 0, Pa
    flow_frac: object          # t -> pump flow fraction c(t)
    dp_resist: object          # (W, T) -> Pa (signed)
    buoyancy: object           # (Tc, To, upward) -> Pa
    h_film: object             # (W, T) -> W/(m2 K)
    cp: object                 # T -> J/(kg K)
    g_lam: np.ndarray          # decay groups, 1/s
    g_a: np.ndarray            # equilibrium power share per group (of P_f)
    g_H0: np.ndarray           # initial group powers / P_f0
    act: tuple                 # (R, lam1, lam2, E1 MeV, E2 MeV, Q MeV, N1_0, N2_0)
    scram_worth: float         # absolute reactivity
    scram_delay: float
    scram_time: float
    trip_flow: float
    T_cap: float = 99.9        # property tables stop at 100 C

    def pf0(self) -> float:
        """Initial fission power so that the total heat is P_init."""
        R, l1, l2, E1, E2, Q, n1, n2 = self.act
        share = (1.0 - self.g_a.sum() - R * (E1 + E2) / Q) + self.g_H0.sum() + \
            (l1 * n1 * E1 + l2 * n2 * E2) / Q
        return self.P_init / share


def lof_rhs(t, y, M: LofModel, t_trip):
    k = M.kin
    nm = k.m
    n = y[0]
    cvec = y[1:1 + nm]
    Tf, Tc, W = y[1 + nm], y[2 + nm], y[3 + nm]
    H = y[4 + nm:4 + nm + len(M.g_lam)]
    N1, N2 = y[-2], y[-1]
    R, l1, l2, E1, E2, Q, _, _ = M.act
    Pf0 = M.pf0()
    Tc_p = min(Tc, M.T_cap)
    rho = M.af * (Tf - M._Tf0) + M.ac * (Tc - M._Tc0)
    if t_trip is not None:
        x = (t - t_trip - M.scram_delay) / M.scram_time
        rho -= M.scram_worth * min(1.0, max(0.0, x))
    A = M.pk_matrix(rho, k)
    dnc = A @ np.concatenate(([n], cvec))
    P_prompt = (1.0 - M.g_a.sum() - R * (E1 + E2) / Q) * n * Pf0
    P_act = (l1 * N1 * E1 + l2 * N2 * E2) / Q * Pf0
    P_heat = P_prompt + H.sum() * Pf0 + P_act
    hA = 1.0 / (1.0 / (M.h_film(W, Tc_p) * M.area) + M.R_cond)
    q = hA * (Tf - Tc)
    cp = M.cp(Tc_p)
    dTf = ((1.0 - M.fd) * P_heat - q) / M.Cf
    dTc = (M.fd * P_heat + q - 2.0 * abs(W) * cp * (Tc - M.Tin)) / M.Cc
    To = min(2.0 * Tc - M.Tin, M.T_cap)
    drive = M.dp_drive0 * M.flow_frac(t) ** 2
    dW = (drive - M.dp_resist(W, Tc_p) - M.buoyancy(Tc_p, To, W < 0)) / M.LA
    dH = M.g_lam * (M.g_a * n - H)
    dN1 = R * n - l1 * N1           # atoms per (fission at P_f0) ... scaled
    dN2 = l1 * N1 - l2 * N2
    return np.concatenate((dnc, [dTf, dTc, dW], dH, [dN1, dN2]))


def lof_simulate(M: LofModel, t_end: float, t_eval=None, rtol=1e-7,
                 atol=1e-9, max_step=0.5):
    """Integrate the LOF model from steady state at P_init with full flow.
    The trip happens when the pump flow fraction falls to `trip_flow`."""
    from scipy.optimize import brentq
    k = M.kin
    nm = k.m
    Pf0 = M.pf0()
    R, l1, l2, E1, E2, Q, N10, N20 = M.act
    P_heat0 = M.P_init
    # steady temperatures at full flow
    Tc0 = M.Tin
    for _ in range(50):                       # cp at the node temperature
        Tc0 = M.Tin + P_heat0 / (2.0 * M.W0 * M.cp(Tc0))
    hA0 = 1.0 / (1.0 / (M.h_film(M.W0, Tc0) * M.area) + M.R_cond)
    Tf0 = Tc0 + (1.0 - M.fd) * P_heat0 / hA0
    M._Tf0, M._Tc0 = Tf0, Tc0
    # the pump-driven pressure that holds W0 exactly in this state
    M.dp_drive0 = M.dp_resist(M.W0, Tc0) + M.buoyancy(Tc0, 2 * Tc0 - M.Tin, False)
    c0 = k.b / k.l
    y0 = np.concatenate(([1.0], c0, [Tf0, Tc0, M.W0], M.g_H0, [N10, N20]))
    t_trip = brentq(lambda s: M.flow_frac(s) - M.trip_flow, 0.0, t_end)
    sols = []
    s1 = integrate.solve_ivp(lof_rhs, (0.0, t_trip), y0, method="Radau",
                             rtol=rtol, atol=atol, max_step=max_step,
                             args=(M, None), dense_output=True)
    s2 = integrate.solve_ivp(lof_rhs, (t_trip, t_end), s1.y[:, -1], method="Radau",
                             rtol=rtol, atol=atol, max_step=max_step,
                             args=(M, t_trip), dense_output=True)
    sols = [s1, s2]
    if t_eval is None:
        t_eval = np.concatenate((s1.t, s2.t[1:]))
    Y = np.array([(s1.sol(x) if x <= t_trip else s2.sol(x)) for x in t_eval]).T
    return t_eval, Y, t_trip, (Tf0, Tc0)
