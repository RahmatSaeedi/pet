"""Chapter 13 model: reactor dynamics with reactivity feedback (pure functions).

Point kinetics with six delayed families coupled to a lumped thermal model,
zero-power and closed-loop transfer functions, linear stability (poles),
the Nordheim-Fuchs excursion, a two-mode xenon-tilt model and helpers for
fitting published data. No data are read here: callers pass numbers that
come from the register (companion/ch13/common.py).

Units: time s, power W, temperature C, reactivity absolute (dk/k).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


# ----------------------------------------------------------------- kinetics
@dataclass(frozen=True)
class Kin:
    beta_i: tuple
    lam: tuple
    Lam: float                      # prompt generation time, s

    @property
    def beta(self) -> float:
        return float(sum(self.beta_i))

    # the same accessors as Chapter 12's Kin, so either set works everywhere
    @property
    def b(self) -> np.ndarray:
        return np.asarray(self.beta_i, float)

    @property
    def l(self) -> np.ndarray:  # noqa: E743
        return np.asarray(self.lam, float)

    @property
    def m(self) -> int:
        return len(self.beta_i)


_PK = None


def reference_kinetics():
    """Chapter 12's model module: the book's reference point-kinetics solver
    (solve, matrix, inhour_roots, step_exact), loaded under a unique name."""
    global _PK
    if _PK is None:
        from homayoun.chapters import load
        _PK = load(12, "model")
    return _PK


def make_kin(beta_i, lam, Lam) -> Kin:
    return Kin(tuple(float(b) for b in beta_i), tuple(float(x) for x in lam),
               float(Lam))


def rho_inhour(w, k: Kin):
    """Reactivity that gives the asymptotic inverse period w (inhour)."""
    w = np.asarray(w, dtype=complex if np.iscomplexobj(w) else float)
    return w * k.Lam + sum(b * w / (w + l) for b, l in zip(k.beta_i, k.lam))


def inhour_roots(rho: float, k: Kin) -> np.ndarray:
    """All seven roots of the inhour equation for a step rho (sorted)."""
    p = np.poly1d([k.Lam, -rho])          # (Lam w - rho) prod(w + l)
    for l in k.lam:
        p = p * np.poly1d([1.0, l])
    for i, (b, l) in enumerate(zip(k.beta_i, k.lam)):
        q = np.poly1d([b, 0.0])
        for j, l2 in enumerate(k.lam):
            if j != i:
                q = q * np.poly1d([1.0, l2])
        p = p + q
    r = np.roots(p.coeffs)
    return np.sort(r.real)


def step_response_exact(rho: float, k: Kin, t) -> np.ndarray:
    """n(t)/n0 after a step rho from equilibrium at zero power (no feedback),
    by residues at the inhour roots (Laplace inversion)."""
    t = np.asarray(t, float)
    out = np.zeros_like(t)
    for w in inhour_roots(rho, k):
        num = k.Lam + sum(b / (w + l) for b, l in zip(k.beta_i, k.lam))
        den = k.Lam + sum(b * l / (w + l) ** 2 for b, l in zip(k.beta_i, k.lam))
        out += num / den * np.exp(w * t)
    return out


def prompt_inverse_period(rho: float, k: Kin) -> float:
    """Prompt approximation alpha = (rho - beta)/Lam (above prompt critical)."""
    return (rho - k.beta) / k.Lam


# ----------------------------------------------------------------- thermal
@dataclass(frozen=True)
class Thermal:
    """Two-node lumped core: fuel node (meat + clad) and coolant node (water
    in the channels). With nodes = 1 the two are one node of heat capacity
    Cf + Cc cooled by the flow (hA is not used)."""
    Cf: float          # J/K
    Cc: float          # J/K
    hA: float          # W/K at nominal flow
    Wcp: float         # W/K at nominal flow (mass flow x cp)
    Tin: float         # C
    fd: float = 0.0    # fraction of power deposited directly in the coolant
    h_exp: float = 0.8  # hA proportional to flow**h_exp
    nodes: int = 2


@dataclass(frozen=True)
class Feedback:
    af: float          # 1/K, fuel temperature (Doppler)
    ac: float          # 1/K, coolant temperature + density


def steady_temps(P: float, th: Thermal, flow: float = 1.0) -> tuple[float, float]:
    """(T_fuel, T_coolant_mean) at steady power P; T_c is the mean of inlet
    and outlet, so the outlet is 2 T_c - T_in."""
    Tc = th.Tin + P / (2.0 * th.Wcp * flow)
    if th.nodes == 1:
        return Tc, Tc
    Tf = Tc + (1.0 - th.fd) * P / (th.hA * flow ** th.h_exp)
    return Tf, Tc


def power_defect(P: float, th: Thermal, fb: Feedback) -> float:
    """Reactivity change from zero power (T = T_in everywhere) to power P."""
    Tf, Tc = steady_temps(P, th)
    return fb.af * (Tf - th.Tin) + fb.ac * (Tc - th.Tin)


def dittus_boelter(Re: float, Pr: float) -> float:
    return 0.023 * Re ** 0.8 * Pr ** 0.4


def channel_hydraulics(width: float, gap: float, flow_m3s: float, n_ch: int,
                       rho: float, mu: float, k: float, cp: float) -> dict:
    """Rectangular channel width x gap (m); returns velocity, D_h, Re, Pr, Nu, h."""
    A = width * gap
    Dh = 4 * A / (2 * (width + gap))
    v = flow_m3s / (n_ch * A)
    Re = rho * v * Dh / mu
    Pr = mu * cp / k
    Nu = dittus_boelter(Re, Pr)
    return dict(A=A, Dh=Dh, v=v, Re=Re, Pr=Pr, Nu=Nu, h=Nu * k / Dh)


# --------------------------------------------------- reactivity programmes
def ramp(rate: float, t0: float = 0.0, rho_max: float | None = None):
    """External reactivity: linear ramp from t0 at `rate` (1/s), capped."""
    def f(t):
        r = rate * max(0.0, t - t0)
        return min(r, rho_max) if rho_max is not None else r
    return f


def step(rho: float, t0: float = 0.0):
    return lambda t: rho if t >= t0 else 0.0


def exp_flow(tau: float, t0: float = 0.0):
    """Relative flow exp(-(t - t0)/tau) after t0, 1 before."""
    return lambda t: 1.0 if t <= t0 else math.exp(-(t - t0) / tau)


@dataclass(frozen=True)
class Scram:
    """Benchmark-type shutdown: when the trip condition is met, after
    `delay` a negative reactivity `worth` is inserted linearly in
    `duration`. Problem-definition parameters, not setpoints."""
    worth: float
    delay: float
    duration: float
    p_trip: float | None = None      # W
    flow_trip: float | None = None   # relative flow


def scram_rho(sc: Scram, t_trip: float | None, t: float) -> float:
    if t_trip is None:
        return 0.0
    x = (t - t_trip - sc.delay) / sc.duration
    return -sc.worth * min(1.0, max(0.0, x))


# ----------------------------------------------------- point kinetics + T
@dataclass
class Result:
    t: np.ndarray
    P: np.ndarray
    Tf: np.ndarray
    Tc: np.ndarray
    E: np.ndarray
    rho_ext: np.ndarray
    rho_fb: np.ndarray
    flow: np.ndarray
    t_trip: float | None
    # dense output of the integrator: list of (t0, t1, OdeSolution, P0)
    dense: list | None = field(default=None, repr=False)

    def peak(self) -> tuple[float, float]:
        i = int(np.argmax(self.P))
        return float(self.t[i]), float(self.P[i])

    def state(self, t: float) -> np.ndarray | None:
        """Integrator state at time t from its dense output (None if absent)."""
        if not self.dense:
            return None
        for t0, t1, sol, _ in self.dense:
            if t0 - 1e-12 <= t <= t1 + 1e-12:
                return sol(t)
        return None

    def at(self, name: str, t: float) -> float:
        """Value at time t: from the integrator's dense output for P, T_f,
        T_c and E (accurate to the solver tolerance), else interpolated."""
        y = self.state(t) if name in ("P", "Tf", "Tc", "E") else None
        if y is not None:
            P0 = self.dense[0][3]
            return float({"P": y[0] * P0, "Tf": y[7], "Tc": y[8],
                          "E": y[9]}[name])
        return float(np.interp(t, self.t, getattr(self, name)))


def _rhs(t, y, k, th, fb, rho_ext, flow_f, sc, t_trip, T0f, T0c, Pnorm):
    P = y[0] * Pnorm
    C = y[1:7]
    Tf, Tc = y[7], y[8]
    w = flow_f(t)
    if th.nodes == 1:
        rho_fb = (fb.af + fb.ac) * (Tc - T0c)
    else:
        rho_fb = fb.af * (Tf - T0f) + fb.ac * (Tc - T0c)
    rho = rho_ext(t) + rho_fb + (scram_rho(sc, t_trip, t) if sc else 0.0)
    # neutron block: Chapter 12's reference matrix on [n, Lambda C]
    A = reference_kinetics().matrix(rho, k)
    dnc = A @ np.concatenate(([y[0]], k.Lam * C))
    dn, dC = dnc[0], dnc[1:] / k.Lam
    if th.nodes == 1:
        C1 = th.Cf + th.Cc
        dTc = (P - 2.0 * th.Wcp * w * (Tc - th.Tin)) / C1
        dTf = dTc
    else:
        q = th.hA * w ** th.h_exp * (Tf - Tc)
        dTf = ((1.0 - th.fd) * P - q) / th.Cf
        dTc = (th.fd * P + q - 2.0 * th.Wcp * w * (Tc - th.Tin)) / th.Cc
    return np.concatenate(([dn], dC, [dTf, dTc, P]))


def simulate(k: Kin, th: Thermal, fb: Feedback, P0: float, t_end: float,
             rho_ext=None, flow=None, scram: Scram | None = None,
             rtol: float = 1e-8, atol: float = 1e-12, max_step: float = 0.01,
             method: str = "Radau") -> Result:
    """Integrate point kinetics with lumped feedback from steady state at P0.
    Power is carried as n = P/P0. The scram, if any, is triggered by an event
    (power >= p_trip or flow <= flow_trip) and then applied from that time."""
    rho_ext = rho_ext or (lambda t: 0.0)
    flow = flow or (lambda t: 1.0)
    T0f, T0c = steady_temps(P0, th)
    y0 = np.concatenate(([1.0], np.array(k.beta_i) / (k.Lam * np.array(k.lam)),
                         [T0f, T0c, 0.0]))
    segs, t_trip, t0 = [], None, 0.0
    while True:
        events = []
        if scram is not None and t_trip is None:
            if scram.p_trip is not None:
                ev = lambda t, y, *a: y[0] * P0 - scram.p_trip   # noqa: E731
                ev.terminal, ev.direction = True, 1
                events.append(ev)
            if scram.flow_trip is not None:
                ev2 = lambda t, y, *a: flow(t) - scram.flow_trip  # noqa: E731
                ev2.terminal, ev2.direction = True, -1
                events.append(ev2)
        sol = solve_ivp(_rhs, (t0, t_end), y0, method=method, rtol=rtol,
                        atol=atol, max_step=max_step, events=events or None,
                        dense_output=True,
                        args=(k, th, fb, rho_ext, flow, scram, t_trip, T0f,
                              T0c, P0))
        segs.append(sol)
        hit = [e for e in (sol.t_events or []) if len(e)]
        if hit and t_trip is None:
            t_trip = float(min(e[0] for e in hit))
            t0, y0 = float(sol.t[-1]), sol.y[:, -1].copy()
            if t0 >= t_end:
                break
            continue
        break
    t = np.concatenate([s.t if i == 0 else s.t[1:] for i, s in enumerate(segs)])
    Y = np.concatenate([s.y if i == 0 else s.y[:, 1:] for i, s in enumerate(segs)], axis=1)
    dense = [(float(s.t[0]), float(s.t[-1]), s.sol, P0) for s in segs]
    t, Y = _refine_peak(t, Y, dense)
    P = Y[0] * P0
    Tf, Tc = Y[7], Y[8]
    if th.nodes == 1:
        rfb = (fb.af + fb.ac) * (Tc - T0c)
    else:
        rfb = fb.af * (Tf - T0f) + fb.ac * (Tc - T0c)
    rex = np.array([rho_ext(x) + (scram_rho(scram, t_trip, x) if scram else 0.0)
                    for x in t])
    fl = np.array([flow(x) for x in t])
    return Result(t, P, Tf, Tc, Y[9], rex, rfb, fl, t_trip, dense)


def _refine_peak(t, Y, dense):
    """Insert the true power maximum (from the dense output) between the
    solver points, so that argmax-based peak values do not depend on where
    the adaptive steps happened to land."""
    i = int(np.argmax(Y[0]))
    if i == 0 or i == len(t) - 1:
        return t, Y
    lo, hi = float(t[i - 1]), float(t[i + 1])
    seg = next((d for d in dense if d[0] <= lo and hi <= d[1]), None)
    if seg is None:
        return t, Y
    res = minimize_scalar(lambda x: -seg[2](x)[0], bounds=(lo, hi),
                          method="bounded", options={"xatol": 1e-9})
    ts = float(res.x)
    if abs(ts - t[i]) < 1e-12:
        return t, Y
    j = int(np.searchsorted(t, ts))
    return np.insert(t, j, ts), np.insert(Y, j, seg[2](ts), axis=1)


def min_period(res: Result, t_max: float | None = None) -> float:
    """Smallest positive period P/(dP/dt) along the solution (s)."""
    t, P = res.t, res.P
    m = slice(None) if t_max is None else (t <= t_max)
    lp = np.log(P[m])
    d = np.diff(lp) / np.diff(t[m])
    d = d[np.isfinite(d)]
    return float(1.0 / d.max())


# ------------------------------------------------- fixed-step teaching methods
def rhs_function(k: Kin, th: Thermal, fb: Feedback, P0: float, rho_ext=None):
    """f(t, y) of the coupled model (state as in simulate) for hand-made
    integrators: y = [n, c_1..c_6, T_f, T_c, E]."""
    rho_ext = rho_ext or (lambda t: 0.0)
    T0f, T0c = steady_temps(P0, th)
    flow = lambda t: 1.0  # noqa: E731
    return lambda t, y: _rhs(t, y, k, th, fb, rho_ext, flow, None, None,
                             T0f, T0c, P0)


def initial_state(k: Kin, th: Thermal, P0: float) -> np.ndarray:
    T0f, T0c = steady_temps(P0, th)
    return np.concatenate(([1.0], np.array(k.beta_i) / (k.Lam * np.array(k.lam)),
                           [T0f, T0c, 0.0]))


def explicit_euler(f, y0, t_end: float, h: float) -> np.ndarray:
    """y_{j+1} = y_j + h f(t_j, y_j); returns the state at t_end."""
    y, t = np.array(y0, float), 0.0
    for _ in range(int(round(t_end / h))):
        y = y + h * f(t, y)
        t += h
        if not np.all(np.isfinite(y)) or abs(y[0]) > 1e30:
            return np.full_like(y, np.nan)
    return y


def numerical_jacobian(f, t: float, y: np.ndarray, eps: float = 1e-7) -> np.ndarray:
    f0 = f(t, y)
    J = np.zeros((len(y), len(y)))
    for j in range(len(y)):
        d = eps * max(1.0, abs(y[j]))
        yp = y.copy()
        yp[j] += d
        J[:, j] = (f(t, yp) - f0) / d
    return J


def implicit_euler(f, y0, t_end: float, h: float, tol: float = 1e-10,
                   max_newton: int = 20) -> tuple[np.ndarray, int]:
    """Backward Euler y_{j+1} = y_j + h f(t_{j+1}, y_{j+1}); each step solves
    g(z) = z - y_j - h f(t_{j+1}, z) = 0 by Newton with the Jacobian
    I - h df/dy. Returns the state at t_end and the largest Newton count."""
    y, t, worst = np.array(y0, float), 0.0, 0
    I = np.eye(len(y))
    for _ in range(int(round(t_end / h))):
        t1, z = t + h, y.copy()
        for it in range(1, max_newton + 1):
            g = z - y - h * f(t1, z)
            dz = np.linalg.solve(I - h * numerical_jacobian(f, t1, z), -g)
            z = z + dz
            if np.max(np.abs(dz) / np.maximum(1.0, np.abs(z))) < tol:
                break
        worst = max(worst, it)
        y, t = z, t1
    return y, worst


# ------------------------------------------------- transfer functions
def G0(s, k: Kin):
    """Zero-power transfer function (dn/n0)/(d rho), rho absolute."""
    s = np.asarray(s, complex)
    return 1.0 / (s * (k.Lam + sum(b / (s + l) for b, l in zip(k.beta_i, k.lam))))


def G0_one_group(s, beta: float, lam: float, Lam: float):
    s = np.asarray(s, complex)
    return 1.0 / (s * (Lam + beta / (s + lam)))


def thermal_tf(s, th: Thermal):
    """(dT_f, dT_c) per watt of power perturbation, two-node or one-node."""
    s = np.asarray(s, complex)
    if th.nodes == 1:
        tc = 1.0 / ((th.Cf + th.Cc) * s + 2.0 * th.Wcp)
        return tc, tc
    a11 = th.Cf * s + th.hA
    a12 = -th.hA
    a21 = -th.hA
    a22 = th.Cc * s + th.hA + 2.0 * th.Wcp
    b1, b2 = 1.0 - th.fd, th.fd
    det = a11 * a22 - a12 * a21
    tf = (b1 * a22 - a12 * b2) / det
    tc = (a11 * b2 - a21 * b1) / det
    return tf, tc


def H_feedback(s, th: Thermal, fb: Feedback, P0: float):
    """Feedback transfer function: d rho_fb per unit dn/n0 at power P0."""
    tf, tc = thermal_tf(s, th)
    if th.nodes == 1:
        return P0 * (fb.af + fb.ac) * tc
    return P0 * (fb.af * tf + fb.ac * tc)


def G_closed(s, k: Kin, th: Thermal, fb: Feedback, P0: float):
    g = G0(s, k)
    return g / (1.0 - g * H_feedback(s, th, fb, P0))


def bode(G, f_hz):
    """Magnitude (absolute) and phase (degrees) on frequencies f (Hz)."""
    val = G(2j * np.pi * np.asarray(f_hz, float))
    return np.abs(val), np.degrees(np.angle(val))


def linear_matrix(k: Kin, th: Thermal, fb: Feedback, P0: float) -> np.ndarray:
    """State matrix of the linearised system around steady state at P0:
    x = [dn, dc_1..dc_6, dT_f, dT_c], c_i normalised by n0."""
    n = 9
    A = np.zeros((n, n))
    lam = np.array(k.lam)
    A[0, 0] = -k.beta / k.Lam
    A[0, 1:7] = lam
    for i, (b, l) in enumerate(zip(k.beta_i, k.lam)):
        A[1 + i, 0] = b / k.Lam
        A[1 + i, 1 + i] = -l
    if th.nodes == 1:
        C1 = th.Cf + th.Cc
        A[0, 8] = (fb.af + fb.ac) / k.Lam
        A[8, 0] = P0 / C1
        A[8, 8] = -2.0 * th.Wcp / C1
        A[7, 7] = -1.0      # dummy decoupled fuel state
        return A
    A[0, 7] = fb.af / k.Lam
    A[0, 8] = fb.ac / k.Lam
    A[7, 0] = (1.0 - th.fd) * P0 / th.Cf
    A[7, 7] = -th.hA / th.Cf
    A[7, 8] = th.hA / th.Cf
    A[8, 0] = th.fd * P0 / th.Cc
    A[8, 7] = th.hA / th.Cc
    A[8, 8] = -(th.hA + 2.0 * th.Wcp) / th.Cc
    return A


def poles(k: Kin, th: Thermal, fb: Feedback, P0: float) -> np.ndarray:
    ev = np.linalg.eigvals(linear_matrix(k, th, fb, P0))
    return ev[np.argsort(-ev.real)]


def critical_value(fun, lo: float, hi: float, tol: float = 1e-10) -> float:
    """Bisection for fun(x) = 0 with a sign change on [lo, hi]."""
    flo = fun(lo)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = fun(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < tol * max(1.0, abs(hi)):
            break
    return 0.5 * (lo + hi)


# ----------------------------------------------------- Nordheim-Fuchs
def nordheim_fuchs(alpha0: float, Lam: float, gamma: float) -> dict:
    """Prompt-critical adiabatic burst with energy feedback rho = rho0 - gamma E.
    alpha0 = (rho0 - beta)/Lam. Returns total energy, peak power, energy to
    peak and the full width at half maximum."""
    E_tot = 2.0 * alpha0 * Lam / gamma
    P_max = alpha0 ** 2 * Lam / (2.0 * gamma)
    fwhm = 4.0 * math.acosh(math.sqrt(2.0)) / alpha0
    return dict(E_tot=E_tot, P_max=P_max, E_peak=E_tot / 2.0, fwhm=fwhm,
                rho_comp=2.0 * alpha0 * Lam)


def nf_shape(t, alpha0: float, P_max: float, t_m: float):
    return P_max / np.cosh(alpha0 * (np.asarray(t) - t_m) / 2.0) ** 2


def adiabatic_burst(k: Kin, rho0: float, gamma: float, P0: float, t_end: float,
                    delayed: bool = True, rtol: float = 1e-9) -> Result:
    """Step rho0 at zero power, energy feedback rho = rho0 - gamma E, no heat
    removal. With delayed = False the precursors are frozen (prompt model)."""
    beta_i = np.array(k.beta_i)
    lam = np.array(k.lam)

    def rhs(t, y):
        n, C, E = y[0], y[1:7], y[7]
        rho = rho0 - gamma * E
        src = float(np.dot(lam, C)) if delayed else k.beta / k.Lam
        dn = (rho - k.beta) / k.Lam * n + src
        dC = (beta_i / k.Lam * n - lam * C) if delayed else 0.0 * C
        return np.concatenate(([dn], dC, [n * P0]))
    y0 = np.concatenate(([1.0], beta_i / (k.Lam * lam), [0.0]))
    sol = solve_ivp(rhs, (0, t_end), y0, method="Radau", rtol=rtol, atol=1e-14,
                    max_step=t_end / 2000)
    P = sol.y[0] * P0
    z = np.zeros_like(P)
    return Result(sol.t, P, z, z, sol.y[7], z + rho0, -gamma * sol.y[7], z + 1,
                  None)


# ----------------------------------------------------- xenon (concept)
def xenon_equilibrium(phi: float, sig: float, lamI: float, lamX: float,
                      gI: float, gX: float, nu: float) -> dict:
    """Equilibrium xenon reactivity magnitude in a one-group sense,
    rho_X = (gI + gX)/nu * phi/(phi + phi_X), phi_X = lamX/sig."""
    phiX = lamX / sig
    return dict(phiX=phiX, rho=(gI + gX) / nu * phi / (phi + phiX),
                rho_max=(gI + gX) / nu)


def bare_separation(R: float, H: float, M2: float, kinf: float) -> dict:
    """Eigenvalue separation (in reactivity) of the first radial-azimuthal
    and first axial harmonics of a bare cylinder from the fundamental,
    modified one-group: k_n = kinf/(1 + M2 B_n^2)."""
    j0, j1 = 2.404825557695773, 3.831705970207512
    B0 = (j0 / R) ** 2 + (math.pi / H) ** 2
    Baz = (j1 / R) ** 2 + (math.pi / H) ** 2
    Bax = (j0 / R) ** 2 + (2 * math.pi / H) ** 2
    d_az = M2 * (Baz - B0) / kinf
    d_ax = M2 * (Bax - B0) / kinf
    return dict(B0=B0, d_az=d_az, d_ax=d_ax, d_min=min(d_az, d_ax))


def xenon_tilt_matrix(phi, sig, lamI, lamX, gI, gX, nu, d_sep, alphaP=0.0):
    """Linear two-mode (tilt) model of iodine and xenon. States are the odd
    perturbations of iodine and xenon written as reactivity (sigma X/Sigma_a).
    The flux tilt a follows quasi-statically: a = rho_odd/(d_sep - alphaP),
    alphaP <= 0 is the power feedback per unit relative power."""
    sp = sig * phi
    R0 = (gI + gX) / nu * sp / (lamX + sp)
    K = 1.0 / (d_sep - alphaP)
    gIs, gXs = gI * sp / nu, gX * sp / nu
    return np.array([[-lamI, -gIs * K],
                     [lamI, -(lamX + sp) - (gXs - sp * R0) * K]])


def xenon_tilt_growth(*args, **kw) -> tuple[float, float]:
    """(largest real part 1/s, oscillation period s or inf)."""
    ev = np.linalg.eigvals(xenon_tilt_matrix(*args, **kw))
    i = int(np.argmax(ev.real))
    im = abs(ev[i].imag)
    return float(ev[i].real), (2 * math.pi / im if im > 0 else math.inf)


# ----------------------------------------------------- data helpers
def slope(x, y) -> float:
    """Least-squares slope of y on x."""
    return float(np.polyfit(np.asarray(x, float), np.asarray(y, float), 1)[0])


def power_law_fit(x, y) -> tuple[float, float]:
    """y = c x^n by least squares in log-log; returns (c, n)."""
    n, lc = np.polyfit(np.log(np.asarray(x, float)), np.log(np.asarray(y, float)), 1)
    return float(math.exp(lc)), float(n)


def drho_from_k(k0: float, k1: float) -> float:
    return 1.0 / k0 - 1.0 / k1


def sqrtT_fit(TC, drho) -> tuple[float, float]:
    """Fit drho = a + b sqrt(T_K) (Doppler law); returns (a, b)."""
    x = np.sqrt(np.asarray(TC, float) + 273.15)
    b, a = np.polyfit(x, np.asarray(drho, float), 1)
    return float(a), float(b)


def interp(x, xs, ys) -> float:
    return float(np.interp(x, xs, ys))


__all__ = [n for n in dir() if not n.startswith("_")] + ["replace"]
