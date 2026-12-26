"""Chapter 4 model: decay chains, branching and radionuclide generators.

Pure functions only (no file or data access): the programs read the data
through inputs.py and pass numbers in. Times in one unit per call; decay
constants carry the inverse of that unit (homayoun.decay convention).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from homayoun.decay import (LN2, lam, daughter_activity, t_max_daughter,
                            equilibrium_ratio, bateman_analytic)

__all__ = ["LN2", "lam", "daughter_activity", "t_max_daughter",
           "equilibrium_ratio", "bateman_analytic"]


# ==========================================================================
# 1. Branching
# ==========================================================================

def partial_lambdas(l_total: float, fractions: list[float]) -> list[float]:
    """Partial decay constants l_i = b_i * l (sum of b_i should be 1)."""
    return [l_total * b for b in fractions]


def partial_half_life(t_half: float, b: float) -> float:
    """Half-life a branch WOULD have alone: T/b (never the observed one)."""
    return t_half / b


# ==========================================================================
# 2. Feeding of one level from a decay scheme (Mo-99 -> Tc-99m)
# ==========================================================================

@dataclass(frozen=True)
class Gamma:
    e: float          # keV
    i: float          # photons per 100 parent decays
    frm: float        # start level, keV
    to: float         # end level, keV
    alpha: float = 0.0  # total conversion coefficient

    @property
    def flow(self) -> float:
        """Transitions per 100 decays: photons plus conversion electrons."""
        return self.i * (1.0 + self.alpha)


def _key(x: float) -> float:
    return round(float(x), 3)


def outflows(gammas: list[Gamma]) -> dict:
    out: dict = {}
    for g in gammas:
        out.setdefault(_key(g.frm), []).append(g)
    return out


# [start: reach]
def reach_probability(level: float, target: float, gammas: list[Gamma],
                      _memo: dict | None = None) -> float:
    """Probability that a nucleus in `level` passes through `target`, using
    the relative transition flows out of every level (an absorbing Markov
    chain on the level scheme)."""
    memo = {} if _memo is None else _memo
    k, tk = _key(level), _key(target)
    if k == tk:
        return 1.0
    if k in memo:
        return memo[k]
    outs = outflows(gammas).get(k, [])
    tot = sum(g.flow for g in outs)
    if k < tk or tot == 0.0:
        memo[k] = 0.0
        return 0.0
    p = sum(g.flow / tot * reach_probability(g.to, target, gammas, memo)
            for g in outs)
    memo[k] = p
    return p
# [end: reach]


def feeding_estimates(beta: list[tuple[float, float]], gammas: list[Gamma],
                      target: float) -> dict:
    """Three estimates (per 100 parent decays) of how many decays pass
    through `target`.

    inflow     direct beta feeding + transitions that END on the target
    bypass     100 - (beta feeding of levels that cannot reach the target
               + transitions from levels that can, into levels that cannot)
    propagated sum over levels of beta feeding x reach probability;
               'propagated_norm' rescales the beta feedings to sum 100
    """
    tk = _key(target)
    b_tot = sum(b for _, b in beta)
    direct = sum(b for lv, b in beta if _key(lv) == tk)
    inflow = direct + sum(g.flow for g in gammas if _key(g.to) == tk)
    memo: dict = {}
    reach = lambda lv: reach_probability(lv, target, gammas, memo)  # noqa: E731
    dead = lambda lv: _key(lv) != tk and reach(lv) == 0.0           # noqa: E731
    lost = sum(b for lv, b in beta if dead(lv))
    lost += sum(g.flow for g in gammas
                if not dead(g.frm) and _key(g.frm) != tk and dead(g.to))
    prop = sum(b * reach(lv) for lv, b in beta)
    return {"beta_total": b_tot, "direct": direct, "inflow": inflow,
            "bypass": 100.0 - lost, "propagated": prop,
            "propagated_norm": 100.0 * prop / b_tot,
            "inflow_norm": 100.0 * inflow / b_tot,
            "bypass_norm": 100.0 * (b_tot - lost) / b_tot}


def feeding_mc(beta, beta_unc, gammas, gamma_unc, target, n=20000, seed=4):
    """Monte Carlo spread of the normalised propagated estimate when every
    tabulated intensity varies independently (normal, truncated at 0)."""
    rng = np.random.default_rng(seed)
    out = np.empty(n)
    for k in range(n):
        bs = [(lv, max(0.0, rng.normal(b, u))) for (lv, b), u in zip(beta, beta_unc)]
        gs = [Gamma(g.e, max(0.0, rng.normal(g.i, u)), g.frm, g.to, g.alpha)
              for g, u in zip(gammas, gamma_unc)]
        out[k] = feeding_estimates(bs, gs, target)["propagated_norm"]
    return float(out.mean()), float(out.std(ddof=1))


# ==========================================================================
# 3. Two-member chain: equilibrium regimes
# ==========================================================================

def regime(l1: float, l2: float) -> str:
    """'secular' (parent > ~100x longer-lived), 'transient', or 'none'."""
    if l1 >= l2:
        return "none"
    return "secular" if l2 / l1 >= 100.0 else "transient"


def a2_at_tmax(a1_0: float, l1: float, l2: float, b: float = 1.0) -> float:
    """Daughter activity at its maximum (pure parent at t=0): equals
    b * A1(t_max), because dA2/dt = 0 means l2 N2 = b l1 N1."""
    return b * a1_0 * math.exp(-l1 * t_max_daughter(l1, l2))


# [start: tmax_residual]
def t_max_residual(l1: float, l2: float, b: float, a1_0: float,
                   a2_0: float) -> float:
    """Time of the daughter maximum when the daughter starts at a2_0.

    From dA2/dt = 0 with A2 = K (e^-l1 t - e^-l2 t) + a2_0 e^-l2 t and
    K = b a1_0 l2 / (l2 - l1):  e^{(l2-l1) t} = (l2/l1) (1 - a2_0/K).
    Valid for l2 > l1 and l2 < l1 alike; returns 0 when the root is not
    at a positive time (the daughter only falls).
    """
    k = b * a1_0 * l2 / (l2 - l1)
    x = (l2 / l1) * (1.0 - a2_0 / k)
    if x <= 0.0:
        return 0.0
    t = math.log(x) / (l2 - l1)
    return t if t > 0.0 else 0.0
# [end: tmax_residual]


def approach_fraction(l1: float, l2: float, t):
    """A2(t) / A2_eq(t) for a pure parent at t=0: 1 - exp(-(l2 - l1) t)."""
    return -np.expm1(-(l2 - l1) * np.asarray(t, dtype=float))


def time_to_fraction(l1: float, l2: float, f: float) -> float:
    """Time for the daughter to reach a fraction f of its equilibrium value
    (relative to the decaying parent)."""
    if not 0.0 < f < 1.0:
        raise ValueError("f must be in (0, 1)")
    return -math.log1p(-f) / (l2 - l1)


# ==========================================================================
# 4. Numerical conditioning of the analytic solution
# ==========================================================================

def two_member_naive(l1: float, l2: float, t: float) -> float:
    """(e^{-l1 t} - e^{-l2 t}) / (l2 - l1): the textbook form."""
    return (math.exp(-l1 * t) - math.exp(-l2 * t)) / (l2 - l1)


def two_member_stable(l1: float, l2: float, t: float) -> float:
    """Same quantity without cancellation: e^{-l1 t} (1 - e^{-d t}) / d,
    with d = l2 - l1 and expm1; exact limit t e^{-l1 t} when d = 0."""
    d = l2 - l1
    if d == 0.0:
        return t * math.exp(-l1 * t)
    return math.exp(-l1 * t) * (-math.expm1(-d * t)) / d


# [start: matrix]
def chain_matrix(lams: list[float], links: list[tuple[int, int, float]]):
    """Rate matrix M for dN/dt = M N. links: (from, to, fraction)."""
    n = len(lams)
    m = np.zeros((n, n))
    for i, li in enumerate(lams):
        m[i, i] = -li
    for i, j, f in links:
        m[j, i] += f * lams[i]
    return m


def solve_expm(m, n0, t):
    """N(t) = expm(M t) N0 for scalar or array t (shape (n,) or (n, k))."""
    from scipy.linalg import expm
    n0 = np.asarray(n0, dtype=float)
    ts = np.atleast_1d(np.asarray(t, dtype=float))
    res = np.array([expm(m * tt) @ n0 for tt in ts]).T
    return res[:, 0] if np.ndim(t) == 0 else res
# [end: matrix]


def with_source(m, rates):
    """Augmented matrix for constant production: an extra 'source' state of
    value 1 that never changes and feeds member i at rates[i]."""
    n = m.shape[0]
    a = np.zeros((n + 1, n + 1))
    a[:n, :n] = m
    a[:n, n] = rates
    return a


def euler_stable_step(lams: list[float]) -> float:
    """Largest stable step of explicit Euler for a decay chain: 2 / max(l)."""
    return 2.0 / max(lams)


# [start: euler]
def euler_chain(lams, n0, h, steps, implicit=False):
    """Linear chain 1 -> 2 -> ... solved with Euler steps of size h.

    explicit: N_i <- N_i + h (l_{i-1} N_{i-1} - l_i N_i)
    implicit: N_i <- (N_i + h l_{i-1} N_{i-1}^new) / (1 + h l_i),
              solved member by member (the matrix is triangular).
    """
    n = [float(x) for x in n0]
    for _ in range(steps):
        new = []
        for i, li in enumerate(lams):
            feed = lams[i - 1] * (new[i - 1] if implicit else n[i - 1]) \
                if i > 0 else 0.0
            if implicit:
                new.append((n[i] + h * feed) / (1.0 + h * li))
            else:
                new.append(n[i] + h * (feed - li * n[i]))
        n = new
    return n
# [end: euler]


def amplification(lam_h: float, implicit: bool = False) -> float:
    """Factor by which one Euler step multiplies N for dN/dt = -l N."""
    return 1.0 / (1.0 + lam_h) if implicit else 1.0 - lam_h


# [start: coeffs]
def bateman_coeffs(lams: list[float], branch: list[float] | None = None):
    """Coefficients c[k][i] with N_k(t)/N_1(0) = sum_i c[k][i] e^{-l_i t}
    for a linear chain started with member 1 only (distinct constants).

    Recursion from dN_k/dt = b_{k-1} l_{k-1} N_{k-1} - l_k N_k:
      c[k][i] = b_{k-1} l_{k-1} c[k-1][i] / (l_k - l_i)   for i < k
      c[k][k] = -sum_{i<k} c[k][i]                        (N_k(0) = 0)
    """
    n = len(lams)
    br = branch or [1.0] * (n - 1)
    c = [[1.0] + [0.0] * (n - 1)]
    for k in range(1, n):
        row = [br[k - 1] * lams[k - 1] * c[k - 1][i] / (lams[k] - lams[i])
               for i in range(k)]
        row.append(-sum(row))
        c.append(row + [0.0] * (n - 1 - k))
    return c
# [end: coeffs]


def eigen_2x2_lower(l1: float, l2: float, b: float = 1.0):
    """Eigenvalues and eigenvectors of M = [[-l1, 0], [b l1, -l2]].

    Returns ((-l1, v1), (-l2, v2)) with v1 = (1, b l1/(l2 - l1)) and
    v2 = (0, 1)."""
    return ((-l1, (1.0, b * l1 / (l2 - l1))), (-l2, (0.0, 1.0)))


# ==========================================================================
# 5. Generator column: ingrowth, elution, schedules
# ==========================================================================

def ingrowth_after_elution(a1: float, a2_res: float, l1: float, l2: float,
                           t, b: float = 1.0):
    """Daughter on the column a time t after an elution that left a2_res,
    with parent activity a1 at the elution."""
    return daughter_activity(a1, l1, l2, t, b=b, a2_0=a2_res)


# [start: periodic]
def periodic_ratio(l1: float, l2: float, b: float, eta: float, tau: float,
                   r0: float | None = None, n: int = 0):
    """Column daughter / parent activity just before an elution, for
    elutions every tau that remove a fraction eta (l2 > l1).

    r_{k+1} = K (1 - q) + (1 - eta) q r_k,  K = b l2/(l2 - l1),
    q = e^{-(l2 - l1) tau}.  Fixed point r* = K (1 - q) / (1 - (1 - eta) q).
    With r0 given, also returns the first n values of r_k.
    """
    k = b * l2 / (l2 - l1)
    q = math.exp(-(l2 - l1) * tau)
    r_star = k * (1.0 - q) / (1.0 - (1.0 - eta) * q)
    seq, r = [], (k if r0 is None else r0)
    for _ in range(n):
        seq.append(r)
        r = k * (1.0 - q) + (1.0 - eta) * q * r
    return r_star, seq
# [end: periodic]


def column_equilibrium(a1: float, l1: float, l2: float, b: float = 1.0) -> float:
    """Daughter on an unused column (transient or secular equilibrium)."""
    return a1 * equilibrium_ratio(l1, l2, b)


def simulate_column(a1_0: float, a2_0: float, l1: float, l2: float,
                    elutions: list[float], eta: float, t_end: float,
                    b: float = 1.0, n_grid: int = 400):
    """Event-driven column history. Returns (eluted, grid) where eluted is
    [(t, activity eluted)] and grid is [(t, A1, A2 on the column)]."""
    events = sorted(e for e in elutions if 0.0 <= e <= t_end)
    a1, a2, t0 = a1_0, a2_0, 0.0
    eluted, segs = [], []
    for te in events + [t_end]:
        segs.append((t0, te, a1, a2))
        dt = te - t0
        a2 = daughter_activity(a1, l1, l2, dt, b=b, a2_0=a2)
        a1 = a1 * math.exp(-l1 * dt)
        if te in events:
            eluted.append((te, eta * a2))
            a2 *= (1.0 - eta)
        t0 = te
    grid = []
    for k in range(n_grid + 1):
        t = t_end * k / n_grid
        for s0, s1, a1s, a2s in segs:
            if s0 <= t <= s1:
                x = t - s0
                grid.append((t, a1s * math.exp(-l1 * x),
                             daughter_activity(a1s, l1, l2, x, b=b, a2_0=a2s)))
                break
    # mark the jumps exactly
    for te, _ in eluted:
        for s0, s1, a1s, a2s in segs:
            if s1 == te:
                x = te - s0
                pre = daughter_activity(a1s, l1, l2, x, b=b, a2_0=a2s)
                grid.append((te, a1s * math.exp(-l1 * x), pre))
                grid.append((te, a1s * math.exp(-l1 * x), pre * (1 - eta)))
    grid.sort(key=lambda r: (r[0], -r[2]))
    return eluted, grid


@dataclass
class Batch:
    t_rel: float          # release time
    a_rel: float          # activity at release
    used: float = 0.0     # activity drawn, referred to the release time
    patients: list = field(default_factory=list)


def batch_from_elution(a2_col: float, eta_el: float, durations: list[float],
                       yield_dc: float, l2: float, t_el: float) -> Batch:
    """Labelled batch released after elution, labelling and QC."""
    t = sum(durations)
    a = a2_col * eta_el * yield_dc * math.exp(-l2 * t)
    return Batch(t_el + t, a)


def serve(batches: list[Batch], inj_times: list[float], a_inj: float,
          eta_post: float, l2: float) -> list[float]:
    """Greedy assignment: each patient (in time order) takes a dose from the
    newest released batch that still holds enough. A dose drawn at t costs
    a_inj / eta_post * e^{l2 (t - t_rel)} of the batch's release activity.
    Returns the injection times that were served."""
    served = []
    for t in sorted(inj_times):
        for bt in sorted((x for x in batches if x.t_rel <= t),
                         key=lambda x: -x.t_rel):
            cost = a_inj / eta_post * math.exp(l2 * (t - bt.t_rel))
            if bt.used + cost <= bt.a_rel * (1 + 1e-12):
                bt.used += cost
                bt.patients.append(t)
                served.append(t)
                break
    return served


def plan_day(a1: float, l1: float, l2: float, eta_el: float,
             durations: list[float], yield_dc: float, eta_post: float,
             a_inj: float, inj_times: list[float], elutions: list[float],
             a2_start: float | None = None, b: float = 1.0):
    """One generator day: column starts at equilibrium unless a2_start is
    given; elutions at the given times. Returns (served, batches)."""
    a2 = column_equilibrium(a1, l1, l2, b) if a2_start is None else a2_start
    t0, batches = 0.0, []
    cur1, cur2 = a1, a2
    for te in sorted(elutions):
        dt = te - t0
        cur2 = daughter_activity(cur1, l1, l2, dt, b=b, a2_0=cur2)
        cur1 *= math.exp(-l1 * dt)
        batches.append(batch_from_elution(cur2, eta_el, durations,
                                          yield_dc, l2, te))
        cur2 *= (1.0 - eta_el)
        t0 = te
    served = serve(batches, inj_times, a_inj, eta_post, l2)
    return served, batches


def best_schedule(a1, l1, l2, eta_el, durations, yield_dc, eta_post, a_inj,
                  inj_times, grid, max_elutions=3, b=1.0):
    """Exhaustive search over elution times on a grid (t measured from the
    day's origin; the column starts at equilibrium). Objective: most patients
    served, then fewest elutions, then most activity left unused at the
    last injection (margin). Returns (served, elutions, batches)."""
    from itertools import combinations
    best = None
    for k in range(1, max_elutions + 1):
        for combo in combinations(grid, k):
            served, batches = plan_day(a1, l1, l2, eta_el, durations, yield_dc,
                                       eta_post, a_inj, inj_times, list(combo), b=b)
            margin = sum(x.a_rel - x.used for x in batches)
            key = (len(served), -k, margin)
            if best is None or key > best[0]:
                best = (key, served, list(combo), batches)
    return best[1], best[2], best[3]


def column_at_day_start(a_cal: float, l1: float, day: float) -> float:
    """Parent activity on a given day after calibration (same time unit)."""
    return a_cal * math.exp(-l1 * day)


def useful_life(a_cal: float, l1: float, a_needed: float, k_eq: float = 1.0) -> float:
    """Time after calibration until k_eq * A1(t) falls to a_needed, where
    k_eq*A1 is the daughter activity that one elution must deliver. 0 if
    already short; inf if a_needed <= 0."""
    if a_needed <= 0:
        return math.inf
    x = k_eq * a_cal / a_needed
    return math.log(x) / l1 if x > 1 else 0.0


def doses_one_batch(a_rel: float, a_inj: float, eta_post: float, l2: float,
                    first_after: float, interval: float) -> int:
    """How many equally spaced doses one released batch supplies."""
    n, used = 0, 0.0
    while True:
        cost = a_inj / eta_post * math.exp(l2 * (first_after + n * interval))
        if used + cost > a_rel:
            return n
        used += cost
        n += 1


# [start: doses_closed]
def doses_closed(a_rel: float, w0: float, g: float) -> int:
    """Doses one batch supplies when the k-th dose (k = 0, 1, ...) costs
    w0 g^k of the release activity: the largest n with
    w0 (g^n - 1) / (g - 1) <= a_rel (geometric sum; g = 1: a_rel // w0)."""
    if a_rel < w0:
        return 0
    if g == 1.0:
        return int(a_rel // w0)
    return int(math.floor(math.log1p(a_rel * (g - 1.0) / w0)
                          / math.log(g) + 1e-12))
# [end: doses_closed]


def cost_per_dose(fixed: float, n_batches: int, cost_batch: float,
                  n_doses: int) -> float:
    if n_doses <= 0:
        return math.inf
    return (fixed + n_batches * cost_batch) / n_doses


# ==========================================================================
# 6. Continuous elution (Sr-82/Rb-82)
# ==========================================================================

def steady_column(a1: float, l2: float, k: float) -> float:
    """Rb-82 on the column during a constant-flow elution with removal rate
    constant k: production l2*A1 (in activity units) = (l2 + k) A2."""
    return l2 * a1 / (l2 + k)


# ==========================================================================
# 7. Impurities, breakthrough ratios, storage
# ==========================================================================

def ratio_growth(r0: float, l_main: float, l_imp: float, t):
    """Activity ratio impurity/main after time t (both decaying freely)."""
    return r0 * np.exp((l_main - l_imp) * np.asarray(t, dtype=float))


def time_to_ratio(r0: float, r: float, l_main: float, l_imp: float) -> float:
    """Time for the ratio to grow from r0 to r (needs l_main > l_imp)."""
    return math.log(r / r0) / (l_main - l_imp)


def storage_time(amps: list[float], lams: list[float], f: float,
                 t_hi: float = 1e9) -> float:
    """Time for a sum of free exponentials sum(a_i e^{-l_i t}) to fall to f
    times its initial value (bisection on a monotone function)."""
    a0 = sum(amps)
    g = lambda t: sum(a * math.exp(-l * t) for a, l in zip(amps, lams)) - f * a0  # noqa: E731
    lo, hi = 0.0, 1.0
    while g(hi) > 0:
        hi *= 2.0
        if hi > t_hi:
            raise ValueError("does not reach the fraction")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# [start: fed_storage]
def fed_amplitudes(a_p: float, a_m: float, l_p: float, l_m: float,
                   b: float) -> tuple[list[float], list[float]]:
    """Total activity of product p plus an impurity m that also feeds p
    (fraction b of its decays), written as a sum of two exponentials:
    (a_p - K a_m) e^{-l_p t} + a_m (1 + K) e^{-l_m t},  K = b l_p/(l_p - l_m)
    (the fed part is the two-member Bateman term with A_2(0) = 0)."""
    k = b * l_p / (l_p - l_m)
    return [a_p - k * a_m, a_m * (1.0 + k)], [l_p, l_m]
# [end: fed_storage]


def breakthrough_with_regrowth(x_e: float, k: float, delta) -> float:
    """Parent/daughter activity ratio in an eluate, the daughter regrowing
    from the parent: X = x_e e^D / (1 + K x_e (e^D - 1)), D = (l2 - l1) t."""
    e = np.exp(np.asarray(delta, dtype=float))
    out = x_e * e / (1.0 + k * x_e * (e - 1.0))
    return float(out) if np.ndim(out) == 0 else out


def replacement_cost(price: float, months: float, served_per_year: float,
                     unserved_per_year: float, batches_per_year: float,
                     cost_batch: float, price_ext: float) -> dict:
    """Annual cost and cost per patient for a replacement interval."""
    gens = 12.0 / months
    annual = gens * price + batches_per_year * cost_batch + unserved_per_year * price_ext
    pts = served_per_year + unserved_per_year
    return {"annual": annual, "per_patient": annual / pts,
            "per_served": (gens * price + batches_per_year * cost_batch)
            / served_per_year if served_per_year else math.inf}
