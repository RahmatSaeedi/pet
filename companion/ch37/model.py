"""Chapter 37 model: pure functions (no register reads, no file output).

Everything that needs the point-kinetics solver, the two-node core or the
loss-of-flow model imports it from Chapters 12, 13 and 22 in common.py; this
module holds only what Chapter 37 adds: order-statistics sample sizes,
draining, heat-up of an uncovered core, pool heat-up and boil-off, the
single-failure enumeration and the frequency classes.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

G = 9.80665          # m/s2, standard gravity (CODATA 2018 conventional value)
SIGMA_SB = 5.670374419e-8   # W/(m2 K4), CODATA 2018


# -------------------------------------------------- order statistics (Wilks)
# [start: wilks_first_order]
def wilks_first_order(gamma: float, beta: float) -> int:
    """Smallest n with 1 - gamma**n >= beta: the largest of n runs exceeds
    the gamma-quantile of the output with confidence at least beta."""
    n = 1
    while 1.0 - gamma ** n < beta:
        n += 1
    return n
# [end: wilks_first_order]


# [start: wilks_confidence]
def wilks_confidence(n: int, gamma: float, r: int = 1) -> float:
    """Confidence that the r-th largest of n runs reaches the gamma-quantile
    from above: P(at least r of the n runs lie above it) = 1 - the binomial
    sum over j < r of C(n, j) (1-gamma)^j gamma^(n-j)."""
    return 1.0 - float(sum(math.comb(n, j) * (1 - gamma) ** j * gamma ** (n - j)
                           for j in range(r)))
# [end: wilks_confidence]


# [start: wilks_order]
def wilks_order(gamma: float, beta: float, r: int = 1) -> int:
    n = r
    while wilks_confidence(n, gamma, r) < beta:
        n += 1
    return n
# [end: wilks_order]


# ------------------------------------------------------------------ draining
# [start: drain_time]
def drain_time(A_pool: float, a_hole: float, h0: float, h1: float,
               Cd: float = 0.62, g: float = G) -> float:
    """Time for the level above the opening to fall from h0 to h1 (m),
    Torricelli with a coefficient of discharge: A dh/dt = -Cd a sqrt(2 g h)."""
    root = math.sqrt(h0) - math.sqrt(h1)
    return A_pool / (Cd * a_hole) * math.sqrt(2.0 / g) * root
# [end: drain_time]


# [start: drain_flow]
def drain_flow(a_hole: float, h: float, Cd: float = 0.62, g: float = G) -> float:
    return Cd * a_hole * math.sqrt(2.0 * g * h)
# [end: drain_flow]


# ----------------------------------------------------- heat-up of a dry core
# [start: heatup]
def heatup(t_grid, P_of_t, C: float, T0: float, h_A: float = 0.0,
           eps_A: float = 0.0, T_amb: float = 38.0):
    """Lumped temperature of a dry core: C dT/dt = P(t) - hA (T - Tamb)
    - eps_A sigma (T^4 - Tamb^4); with h_A = eps_A = 0 it is adiabatic.
    Explicit RK4 on the given grid (K and C offsets handled inside)."""
    t = np.asarray(t_grid, float)
    T = np.empty_like(t)
    T[0] = T0

    def f(tt, TT):
        loss = h_A * (TT - T_amb)
        if eps_A:
            T4 = (TT + 273.15) ** 4 - (T_amb + 273.15) ** 4
            loss += eps_A * SIGMA_SB * T4
        return (P_of_t(tt) - loss) / C

    for i in range(len(t) - 1):
        h = t[i + 1] - t[i]
        k1 = f(t[i], T[i])
        k2 = f(t[i] + h / 2, T[i] + h * k1 / 2)
        k3 = f(t[i] + h / 2, T[i] + h * k2 / 2)
        k4 = f(t[i] + h, T[i] + h * k3)
        T[i + 1] = T[i] + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return T
# [end: heatup]


# ------------------------------------------------------- pool, no heat sink
# [start: pool_state]
def pool_state(t_grid, P_of_t, M_cp: float, T0: float, UA: float = 0.0,
               T_amb: float = 25.0, T_boil: float = 100.0, h_fg: float = 2.257e6):
    """Pool temperature with decay heat P(t) and an optional linear loss UA;
    once T reaches T_boil all of P - UA (T - Tamb) boils water away.
    Returns (T, boiled_mass) on the grid (trapezoid in time)."""
    t = np.asarray(t_grid, float)
    T = np.empty_like(t)
    mb = np.zeros_like(t)
    T[0] = T0
    for i in range(len(t) - 1):
        h = t[i + 1] - t[i]
        Pm = 0.5 * (P_of_t(t[i]) + P_of_t(t[i + 1]))
        q = Pm - UA * (T[i] - T_amb)
        if T[i] >= T_boil and q > 0:
            T[i + 1] = T_boil
            mb[i + 1] = mb[i] + q * h / h_fg
        else:
            Tn = T[i] + q * h / M_cp
            if Tn > T_boil:          # crosses the boiling point inside the step
                frac = (T_boil - T[i]) / (Tn - T[i])
                mb[i + 1] = mb[i] + q * h * (1 - frac) / h_fg
                Tn = T_boil
            else:
                mb[i + 1] = mb[i]
            T[i + 1] = Tn
    return T, mb
# [end: pool_state]


# --------------------------------------------------- single-failure analysis
# [start: failure_sets]
def failure_sets(components: dict, success_logic, max_order: int = 3):
    """Enumerate failure sets up to `max_order` components and report which
    defeat the function. `components`: name -> group label; `success_logic`:
    a function of the set of FAILED names returning True when the safety
    function still succeeds. Returns (single_failures_that_defeat,
    minimal_cut_sets)."""
    names = list(components)
    cuts = []
    for order in range(1, max_order + 1):
        for combo in itertools.combinations(names, order):
            fs = set(combo)
            if success_logic(fs):
                continue
            if any(set(c) <= fs for c in cuts):
                continue
            cuts.append(combo)
    singles = [c[0] for c in cuts if len(c) == 1]
    return singles, cuts
# [end: failure_sets]


# ------------------------------------------------------ frequency classes
# [start: frequency_class]
def frequency_class(f_per_year: float, aoo_min: float = 1e-2,
                    dba_min: float = 1e-6) -> str:
    """Teaching class of an initiating event from its estimated frequency
    (per reactor-year). The two cut-offs are the book's teaching bins."""
    if f_per_year >= aoo_min:
        return "AOO"
    if f_per_year >= dba_min:
        return "DBA"
    return "DEC"
# [end: frequency_class]


# --------------------------------------------------- point-model identities
# [start: prompt_jump_ratio]
def prompt_jump_ratio(rho: float, beta: float) -> float:
    """n(0+)/n(0-) = beta/(beta - rho) for a step below prompt critical."""
    return beta / (beta - rho)
# [end: prompt_jump_ratio]


# [start: percentile_ci]
def percentile_ci(sample, q: float, n_boot: int = 2000, seed: int = 12345):
    """Percentile q of the sample and its bootstrap standard error."""
    rng = np.random.default_rng(seed)
    s = np.asarray(sample, float)
    est = float(np.quantile(s, q))
    bs = [np.quantile(rng.choice(s, len(s)), q) for _ in range(n_boot)]
    return est, float(np.std(bs, ddof=1))
# [end: percentile_ci]
