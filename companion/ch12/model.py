"""Chapter 12 model: point reactor kinetics (pure functions, no I/O).

State vector y = [n, c_1 .. c_6] with n = P/P0 (relative power) and
c_i = Lambda * C_i (precursor "power equivalents"), so that

    dn/dt   = ((rho - beta) n + sum_i lam_i c_i) / Lambda
    dc_i/dt = beta_i n - lam_i c_i

and the critical equilibrium is c_i = beta_i n / lam_i.  All reactivities
are absolute (dk/k); helpers convert dollars with the set's beta.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import integrate, linalg, optimize


# ---------------------------------------------------------------- data sets
@dataclass(frozen=True)
class Kin:
    """Six-group kinetics parameters: beta_i, lam_i (1/s), Lambda (s)."""
    name: str
    beta_i: tuple
    lam: tuple
    Lam: float

    @property
    def beta(self) -> float:
        return float(sum(self.beta_i))

    @property
    def b(self) -> np.ndarray:
        return np.asarray(self.beta_i, float)

    @property
    def l(self) -> np.ndarray:
        return np.asarray(self.lam, float)

    @property
    def m(self) -> int:
        return len(self.beta_i)


def make_set(name, beta_i, lam, Lam) -> Kin:
    return Kin(name, tuple(float(x) for x in beta_i), tuple(float(x) for x in lam),
               float(Lam))


def from_abundances(name, a, lam, beta, Lam) -> Kin:
    """beta_i = beta * a_i (a_i relative abundances summing to one)."""
    a = np.asarray(a, float)
    return make_set(name, beta * a / a.sum(), lam, Lam)


def one_group_lambda(k: Kin) -> float:
    """Mean-life weighted single decay constant: 1/lam = sum (b_i/b)/lam_i."""
    return k.beta / float(np.sum(k.b / k.l))


def collapse_one_group(k: Kin) -> Kin:
    return make_set(k.name + " (1 group)", [k.beta], [one_group_lambda(k)], k.Lam)


def mean_delay(k: Kin) -> float:
    """Mean delay of a delayed neutron, s: sum (b_i/b) / lam_i."""
    return float(np.sum(k.b / k.l)) / k.beta


def effective_lifetime(k: Kin, ell: float | None = None) -> float:
    """Average time per generation with delayed neutrons:
    (1 - beta) ell + sum beta_i (ell + 1/lam_i) = ell + sum beta_i / lam_i."""
    ell = k.Lam if ell is None else ell
    return ell + float(np.sum(k.b / k.l))


def mixture(name, sets_fractions, Lam) -> Kin:
    """Fission-weighted mixture of nuclide sets with the same group count.
    beta_i = sum_k F_k beta_ik;  lam_i = sum F_k beta_ik lam_ik / beta_i
    (precursor-production weighting)."""
    b = np.zeros(sets_fractions[0][0].m)
    bl = np.zeros_like(b)
    for s, f in sets_fractions:
        b += f * s.b
        bl += f * s.b * s.l
    return make_set(name, b, bl / b, Lam)


# ---------------------------------------------------------------- inhour
def rho_of_omega(omega, k: Kin):
    """Inhour relation rho(omega) = omega Lambda + sum beta_i omega/(omega+lam_i)."""
    w = np.asarray(omega, float)
    return w * k.Lam + np.sum(k.b[:, None] * w[None, ...] / (w[None, ...] + k.l[:, None]),
                              axis=0) if w.ndim else \
        float(w * k.Lam + np.sum(k.b * w / (w + k.l)))


def drho_domega(omega: float, k: Kin) -> float:
    return k.Lam + float(np.sum(k.b * k.l / (omega + k.l) ** 2))


def inhour_roots(rho: float, k: Kin) -> np.ndarray:
    """All m+1 roots of rho(omega) = rho, largest first (rho != 0)."""
    f = lambda w: rho_of_omega(w, k) - rho  # noqa: E731
    lam = np.sort(k.l)
    eps = 1e-12
    roots = []
    # largest root: above -lam_min; rho(w) increases from -inf to +inf there
    lo, hi = -lam[0] + eps * max(1.0, lam[0]), 1.0
    while f(hi) < 0:
        hi *= 4.0
    roots.append(optimize.brentq(f, lo, hi, xtol=1e-15, rtol=1e-14, maxiter=500))
    # one root between each pair of poles
    for a, b in zip(lam[:-1], lam[1:]):
        lo, hi = -b * (1 - 1e-13), -a * (1 + 1e-13)
        roots.append(optimize.brentq(f, lo, hi, xtol=1e-15, rtol=1e-14, maxiter=500))
    # most negative root: below -lam_max
    hi = -lam[-1] * (1 + 1e-13)
    lo = hi - 1.0
    while f(lo) > 0:
        lo = hi - 4.0 * (hi - lo)
    roots.append(optimize.brentq(f, lo, hi, xtol=1e-15, rtol=1e-14, maxiter=500))
    return np.array(sorted(roots, reverse=True))


def stable_period(rho: float, k: Kin) -> float:
    """Asymptotic period T = 1/omega_1 (s); negative for rho < 0."""
    return 1.0 / inhour_roots(rho, k)[0]


def rho_from_period(T: float, k: Kin) -> float:
    return float(rho_of_omega(1.0 / T, k))


def doubling_time(T: float) -> float:
    return T * math.log(2.0)


def inhour_unit(k: Kin) -> float:
    """Reactivity that gives a stable period of one hour (absolute)."""
    return rho_from_period(3600.0, k)


def period_small_rho(rho: float, k: Kin) -> float:
    """Small-reactivity limit T = (Lambda + sum beta_i/lam_i) / rho."""
    return (k.Lam + float(np.sum(k.b / k.l))) / rho


def period_prompt(rho: float, k: Kin) -> float:
    """Prompt-supercritical limit T = Lambda / (rho - beta)."""
    return k.Lam / (rho - k.beta)


def step_residues(rho: float, k: Kin) -> tuple[np.ndarray, np.ndarray]:
    """Exact step response from critical equilibrium:
    n(t) = sum_j A_j exp(omega_j t), A_j = (rho/omega_j) / rho'(omega_j)."""
    w = inhour_roots(rho, k)
    A = np.array([(rho / wj) / drho_domega(wj, k) for wj in w])
    return w, A


def step_exact(rho: float, k: Kin, t) -> np.ndarray:
    w, A = step_residues(rho, k)
    t = np.asarray(t, float)
    return np.sum(A[:, None] * np.exp(np.outer(w, t)), axis=0)


# ---------------------------------------------------------------- one group
def one_group_roots(rho: float, beta: float, lam: float, Lam: float):
    """Roots of Lambda w^2 + (beta - rho + lam Lambda) w - lam rho = 0."""
    a, b, c = Lam, beta - rho + lam * Lam, -lam * rho
    d = math.sqrt(b * b - 4 * a * c)
    return (-b + d) / (2 * a), (-b - d) / (2 * a)


# [start: onegroup]
def one_group_amplitudes(rho, beta, lam, Lam):
    """Roots and amplitudes of the one-group step response from equilibrium:
    n(t) = A1 exp(w1 t) + A2 exp(w2 t), with n(0) = 1 and c(0) = beta/lam
    (c = Lambda C), so that A1 + A2 = 1 and
    A1/(w1 + lam) + A2/(w2 + lam) = 1/lam."""
    w1, w2 = one_group_roots(rho, beta, lam, Lam)
    # second condition times lam: A1 lam/(w1+lam) + A2 lam/(w2+lam) = 1
    g1, g2 = lam / (w1 + lam), lam / (w2 + lam)
    A1 = (1.0 - g2) / (g1 - g2)
    return w1, w2, A1, 1.0 - A1
# [end: onegroup]


def one_group_approx_roots(rho, beta, lam, Lam):
    """Unequal-coefficient approximations of the two one-group roots."""
    return lam * rho / (beta - rho), -(beta - rho) / Lam


def pja_ramp_one_group(a, beta, lam, t):
    """Prompt-jump, one-group power for a ramp rho = a t from equilibrium:
    n(t) = exp(-lam t) * (beta / (beta - a t)) ** ((lam beta + a) / a)."""
    t = np.asarray(t, float)
    return np.exp(-lam * t) * (beta / (beta - a * t)) ** ((lam * beta + a) / a)


def one_group_step(rho: float, beta: float, lam: float, Lam: float, t):
    k = make_set("1g", [beta], [lam], Lam)
    return step_exact(rho, k, t)


def one_group_approx(rho: float, beta: float, lam: float, t):
    """Prompt-jump one-group solution (Lambda -> 0):
    n = beta/(beta-rho) exp(lam rho t/(beta-rho)) - rho/(beta-rho) exp(-(beta-rho) t/Lambda)
    without the fast term."""
    t = np.asarray(t, float)
    return beta / (beta - rho) * np.exp(lam * rho * t / (beta - rho))


# ---------------------------------------------------------------- prompt jump
def prompt_jump_ratio(rho: float, beta: float) -> float:
    """n(0+)/n(0-) = beta / (beta - rho) for a step from equilibrium."""
    return beta / (beta - rho)


# ---------------------------------------------------------------- ODE solvers
def matrix(rho: float, k: Kin) -> np.ndarray:
    m = k.m
    A = np.zeros((m + 1, m + 1))
    A[0, 0] = (rho - k.beta) / k.Lam
    A[0, 1:] = k.l / k.Lam
    A[1:, 0] = k.b
    A[1:, 1:] = -np.diag(k.l)
    return A


def equilibrium(k: Kin, n0: float = 1.0) -> np.ndarray:
    return np.concatenate([[n0], k.b * n0 / k.l])


def eigen_info(rho: float, k: Kin) -> np.ndarray:
    return np.sort(np.linalg.eigvals(matrix(rho, k)).real)[::-1]


def step_expm(rho: float, k: Kin, t) -> np.ndarray:
    y0 = equilibrium(k)
    A = matrix(rho, k)
    return np.array([(linalg.expm(A * ti) @ y0)[0] for ti in np.atleast_1d(t)])


@dataclass
class Solution:
    t: np.ndarray
    n: np.ndarray
    c: np.ndarray
    rho: np.ndarray
    nfev: int = 0
    events: dict = field(default_factory=dict)


def solve(rho_fun, k: Kin, t_end: float, t_eval=None, y0=None, source=0.0,
          rtol=1e-9, atol=1e-14, method="Radau", t0=0.0, max_step=np.inf,
          events=None) -> Solution:
    """Six-group point kinetics with a stiff integrator (scipy Radau/BDF).
    rho_fun(t) -> absolute reactivity; source in the same units as dn/dt
    multiplied by Lambda (q = Lambda S / n0)."""
    y0 = equilibrium(k) if y0 is None else np.asarray(y0, float)

    def f(t, y):
        r = rho_fun(t)
        dn = ((r - k.beta) * y[0] + np.dot(k.l, y[1:]) + source) / k.Lam
        return np.concatenate([[dn], k.b * y[0] - k.l * y[1:]])

    def jac(t, y):
        return matrix(rho_fun(t), k)

    sol = integrate.solve_ivp(f, (t0, t_end), y0, method=method, jac=jac,
                              t_eval=t_eval, rtol=rtol, atol=atol,
                              max_step=max_step, events=events, dense_output=False)
    if sol.status < 0:
        raise RuntimeError(sol.message)
    rho = np.array([rho_fun(ti) for ti in sol.t])
    ev = {}
    if events is not None:
        ev = {"t": sol.t_events, "y": sol.y_events}
    return Solution(sol.t, sol.y[0], sol.y[1:], rho, sol.nfev, ev)


def theta_solve(rho_fun, k: Kin, t_end: float, h: float, theta: float = 1.0,
                y0=None) -> Solution:
    """Own fixed-step theta method (theta = 1 backward Euler, 0.5 Crank-
    Nicolson, 0 explicit Euler) for the linear point-kinetics system."""
    y = equilibrium(k) if y0 is None else np.asarray(y0, float)
    nsteps = int(round(t_end / h))
    if abs(nsteps * h - t_end) > 1e-9 * max(1.0, t_end):
        raise ValueError("t_end must be a whole number of steps")
    ts = np.linspace(0.0, nsteps * h, nsteps + 1)
    ys = np.empty((nsteps + 1, k.m + 1))
    ys[0] = y
    I = np.eye(k.m + 1)
    for j in range(nsteps):
        A0 = matrix(rho_fun(ts[j]), k)
        A1 = matrix(rho_fun(ts[j + 1]), k)
        rhs = (I + (1 - theta) * h * A0) @ y
        y = np.linalg.solve(I - theta * h * A1, rhs) if theta > 0 else rhs
        ys[j + 1] = y
    rho = np.array([rho_fun(ti) for ti in ts])
    return Solution(ts, ys[:, 0], ys[:, 1:].T, rho, nsteps)


def explicit_limit(rho: float, k: Kin) -> float:
    """Largest stable explicit-Euler step: 2/|most negative eigenvalue|."""
    return 2.0 / abs(eigen_info(rho, k)[-1])


def pja_solve(rho_fun, k: Kin, t_end: float, t_eval=None, rtol=1e-10,
              atol=1e-14) -> Solution:
    """Prompt-jump approximation: Lambda dn/dt -> 0, so
    n = sum lam_i c_i / (beta - rho)  (valid while rho < beta)."""
    c0 = k.b / k.l

    def nval(t, c):
        return float(np.dot(k.l, c) / (k.beta - rho_fun(t)))

    def f(t, c):
        return k.b * nval(t, c) - k.l * c

    sol = integrate.solve_ivp(f, (0.0, t_end), c0, method="Radau", t_eval=t_eval,
                              rtol=rtol, atol=atol)
    n = np.array([nval(ti, sol.y[:, j]) for j, ti in enumerate(sol.t)])
    rho = np.array([rho_fun(ti) for ti in sol.t])
    return Solution(sol.t, n, sol.y, rho, sol.nfev)


# ---------------------------------------------------------------- reactivity shapes
def step(rho: float):
    return lambda t: rho if t >= 0.0 else 0.0


def ramp(rate: float, rho_max: float | None = None, t_start: float = 0.0):
    """Linear insertion rate (1/s) from t_start, optionally capped."""
    def r(t):
        x = rate * max(0.0, t - t_start)
        return min(x, rho_max) if rho_max is not None else x
    return r


def scram(worth: float, t_s: float, duration: float):
    """Linear negative insertion of `worth` (> 0) starting at t_s."""
    def r(t):
        if t <= t_s:
            return 0.0
        return -worth * min(1.0, (t - t_s) / duration)
    return r


# ---------------------------------------------------------------- benchmark
@dataclass
class Transient:
    t: np.ndarray
    p: np.ndarray            # power, W
    rho: np.ndarray          # external reactivity, $
    t_trip: float
    t_peak: float
    p_peak: float
    e_peak: float            # energy to peak power, J
    e_trip: float            # energy to trip, J
    min_period: float        # s (smallest positive n/(dn/dt))
    rho_peak_dollar: float

    @property
    def t_level(self) -> float:
        """Time the power first reaches the problem's power level, s."""
        return self.t_trip

    @property
    def e_level(self) -> float:
        """Energy released up to that time, J."""
        return self.e_trip


def benchmark_transient(k: Kin, beta_dollar: float, p0: float, ramp_rate: float,
                        ramp_max: float | None, p_trip: float, delay: float,
                        scram_worth: float, scram_time: float, t_end: float,
                        npts: int = 4001, rtol: float = 1e-10) -> Transient:
    """Reactivity-insertion benchmark without feedback: ramp (in $/s, capped
    at ramp_max $), overpower trip at p_trip, delay, then a linear scram of
    scram_worth $ over scram_time.  Powers in W."""
    ins = ramp(ramp_rate * beta_dollar,
               None if ramp_max is None else ramp_max * beta_dollar)

    def trip(t, y):
        return y[0] * p0 - p_trip
    trip.terminal = True
    trip.direction = 1
    t_guess = t_end
    s1 = solve(ins, k, t_guess, rtol=rtol, atol=1e-14 / p0, events=[trip],
               max_step=0.01)
    if not len(s1.events["t"][0]):
        raise RuntimeError("no trip before t_end")
    t_trip = float(s1.events["t"][0][0])
    y_trip = s1.events["y"][0][0]
    t_s = t_trip + delay
    rod = scram(scram_worth * beta_dollar, t_s, scram_time)
    full = lambda t: ins(t) + rod(t)  # noqa: E731
    t2 = np.linspace(t_trip, t_end, npts)
    s2 = solve(full, k, t_end, t_eval=t2, y0=y_trip, t0=t_trip, rtol=rtol,
               atol=1e-14 / p0, max_step=0.002)
    t = np.concatenate([s1.t, s2.t[1:]])
    n = np.concatenate([s1.n, s2.n[1:]])
    rho = np.array([full(ti) for ti in t]) / beta_dollar
    p = n * p0
    # refine the peak on the dense part
    j = int(np.argmax(p))
    t_peak, p_peak = float(t[j]), float(p[j])
    e = integrate.cumulative_trapezoid(p, t, initial=0.0)
    e_trip = float(np.interp(t_trip, t, e))
    e_peak = float(e[j])
    # minimum positive period from the kinetics equation itself
    c_all = np.concatenate([s1.c, s2.c[:, 1:]], axis=1)
    rate = np.array([((full(ti) - k.beta) * ni + np.dot(k.l, ci)) / k.Lam / ni
                     for ti, ni, ci in zip(t, n, c_all.T)])
    pos = rate[rate > 0]
    min_period = float(1.0 / pos.max()) if len(pos) else float("inf")
    return Transient(t, p, rho, t_trip, t_peak, p_peak, e_peak, e_trip,
                     min_period, float(full(t_peak) / beta_dollar))


# ---------------------------------------------------------------- inverse kinetics
def inverse_kinetics(t, n, k: Kin) -> np.ndarray:
    """Reactivity from a power history n(t) (starting at equilibrium):
    rho = beta + Lambda n'/n - sum lam_i c_i / n, with c_i integrated exactly
    for n piecewise linear between samples."""
    t = np.asarray(t, float)
    n = np.asarray(n, float)
    c = k.b * n[0] / k.l
    out = np.empty_like(n)
    dn = np.gradient(n, t)
    out[0] = k.beta + k.Lam * dn[0] / n[0] - np.dot(k.l, c) / n[0]
    for j in range(1, len(t)):
        h = t[j] - t[j - 1]
        e = np.exp(-k.l * h)
        # exact integral of b_i n(s) e^{-lam (t-s)} for linear n
        a0, a1 = n[j - 1], (n[j] - n[j - 1]) / h
        i0 = (1 - e) / k.l
        i1 = (h - i0) / k.l          # int_0^h s e^{-lam (h - s)} ds
        c = c * e + k.b * (a0 * i0 + a1 * i1)
        out[j] = k.beta + k.Lam * dn[j] / n[j] - np.dot(k.l, c) / n[j]
    return out


def fit_period(t, n) -> tuple[float, float]:
    """Least-squares exponential fit ln n = a + t/T; returns (T, stderr of T)."""
    t = np.asarray(t, float)
    y = np.log(np.asarray(n, float))
    A = np.vstack([np.ones_like(t), t]).T
    coef, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
    w = coef[1]
    dof = max(1, len(t) - 2)
    s2 = float(np.sum((y - A @ coef) ** 2)) / dof
    cov = s2 * np.linalg.inv(A.T @ A)
    sw = math.sqrt(cov[1, 1])
    return 1.0 / w, sw / w ** 2


# ---------------------------------------------------------------- spectra
def histogram_mean(E, chi) -> float:
    E = np.asarray(E, float)
    chi = np.asarray(chi, float)
    de = np.diff(E)
    w = chi[:-1] * de
    return float(np.sum(w * 0.5 * (E[:-1] + E[1:])) / np.sum(w))


def histogram_norm(E, chi) -> float:
    E = np.asarray(E, float)
    chi = np.asarray(chi, float)
    return float(np.sum(chi[:-1] * np.diff(E)))


def nonleakage_age(B2: float, tau: float) -> float:
    """Fermi-age non-leakage probability while slowing down."""
    return math.exp(-B2 * tau)


def source_equilibrium(q: float, rho: float) -> float:
    """Point kinetics with a source: n_eq = q / (-rho) with q = Lambda S."""
    return q / (-rho)
