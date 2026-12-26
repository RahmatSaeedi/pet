r"""Chapter 66 model: pure functions (no data, no I/O).  Raw strings only."""
from __future__ import annotations

import math

import numpy as np


# ------------------------------------------------------------------ maintenance policy
def weib_r(t, eta, k):
    return math.exp(-((t / eta) ** k))


def mean_cycle_len(T, eta, k, n=4000):
    """integral of R(t) from 0 to T by Simpson (the expected length of one age-replacement cycle)."""
    h = T / n
    s = weib_r(0, eta, k) + weib_r(T, eta, k)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * weib_r(i * h, eta, k)
    return s * h / 3.0


def age_cost_rate(T, eta, k, cf):
    """cost per unit time, preventive replacement cost 1, failure replacement cost cf."""
    R = weib_r(T, eta, k)
    return (R + cf * (1.0 - R)) / mean_cycle_len(T, eta, k)


def age_opt(eta, k, cf, lo=0.02, hi=6.0, n=4000):
    """best T by scanning a fine grid then refining (T in units of eta)."""
    best = min(((age_cost_rate(x * eta, eta, k, cf), x) for x in np.linspace(lo, hi, n)))
    x0 = best[1]
    a, b = max(lo, x0 - (hi - lo) / n), min(hi, x0 + (hi - lo) / n)
    for _ in range(80):
        c1, c2 = a + (b - a) / 3, b - (b - a) / 3
        if age_cost_rate(c1 * eta, eta, k, cf) < age_cost_rate(c2 * eta, eta, k, cf):
            b = c2
        else:
            a = c1
    x = 0.5 * (a + b)
    return x * eta, age_cost_rate(x * eta, eta, k, cf)


def mttf_weibull(eta, k):
    return eta * math.gamma(1.0 + 1.0 / k)


def run_to_failure_rate(eta, k, cf):
    return cf / mttf_weibull(eta, k)


def optimum_condition(T, eta, k, cf):
    """h(T) * integral R - F(T) - 1/(cf-1): zero at the optimum (the stationarity condition)."""
    h = (k / eta) * (T / eta) ** (k - 1)
    F = 1.0 - weib_r(T, eta, k)
    return h * mean_cycle_len(T, eta, k) - F - 1.0 / (cf - 1.0)


# ------------------------------------------------------------------ RAM
def a_inherent(mtbf, mttr):
    return mtbf / (mtbf + mttr)


def a_operational(mtbm, mdt):
    return mtbm / (mtbm + mdt)


def lognorm_cdf(t, median, s):
    return 0.5 * (1.0 + math.erf(math.log(t / median) / (s * math.sqrt(2.0))))


def lognorm_mean(median, s):
    return median * math.exp(0.5 * s * s)


# ------------------------------------------------------------------ Markov chain with shared crews
def chain_generator(lams, mus, crews, order=None):
    """Generator of n two-state units sharing `crews` repair crews; units in `order` have repair priority.
    State = bit mask of FAILED units.  Repairs go to the highest-priority failed units, at most `crews`."""
    n = len(lams)
    order = list(range(n)) if order is None else list(order)
    N = 1 << n
    Q = np.zeros((N, N))
    for s in range(N):
        for i in range(n):
            if not s >> i & 1:
                Q[s, s | 1 << i] += lams[i]
        failed = [i for i in order if s >> i & 1]
        for i in failed[:crews]:
            Q[s, s & ~(1 << i)] += mus[i]
    for s in range(N):
        Q[s, s] = -Q[s].sum()
    return Q


def steady(Q):
    N = Q.shape[0]
    a = np.vstack([Q.T[:-1], np.ones(N)])
    b = np.zeros(N)
    b[-1] = 1.0
    return np.linalg.solve(a, b)


def avail_of(pi, units):
    """P(all of the `units` up) from the state probabilities pi."""
    mask = sum(1 << i for i in units)
    return float(sum(p for s, p in enumerate(pi) if s & mask == 0))


def simulate_chain(lams, mus, crews, order, years_d, rng):
    """Event-by-event simulation of the same chain; returns the time fraction each unit is up and the total time."""
    n = len(lams)
    t, up = 0.0, [True] * n
    time_up = [0.0] * n
    rep_left = {}
    while t < years_d:
        failed = [i for i in order if not up[i]][:crews]
        rates = [(lams[i], i, "f") for i in range(n) if up[i]] + [(mus[i], i, "r") for i in failed]
        tot = sum(r for r, _, _ in rates)
        dt = rng.expovariate(tot)
        dt = min(dt, years_d - t)
        for i in range(n):
            if up[i]:
                time_up[i] += dt
        t += dt
        if t >= years_d:
            break
        u = rng.random() * tot
        acc = 0.0
        for r, i, kind in rates:
            acc += r
            if u <= acc:
                up[i] = kind == "r"
                break
    return [x / years_d for x in time_up]


# ------------------------------------------------------------------ FMEA / RCM
def rpn(S, O, D):
    return [s * o * d for s, o, d in zip(S, O, D)]


def ranks(values, descending=True):
    order = sorted(range(len(values)), key=lambda i: -values[i] if descending else values[i])
    r = [0] * len(values)
    for pos, i in enumerate(order):
        r[i] = pos + 1
    return r


def rcm_task(hidden, safety_class, pf_days, cheap_inspect):
    """The decision logic: returns the task kind.  safety_class 1 = consequence reaches safety, 0 = operational."""
    if hidden:
        return "failure-finding"
    if pf_days > 0 and cheap_inspect:
        return "on-condition"
    if safety_class:
        return "redesign-or-restore"
    return "run-to-failure"


def pf_detect(pf, tau):
    """probability that an inspection every tau days sees a defect before failure (perfect inspection)."""
    return min(1.0, pf / tau)


def ff_unavail(lam, T, t_test):
    """mean unavailability of a hidden function tested every T hours, downtime t_test hours per test."""
    return lam * T / 2.0 + t_test / T


# ------------------------------------------------------------------ condition monitoring
def fpt_mean_var(D, nu, sd):
    """first passage of a drifting random walk X(t) = nu t + sd W(t) to the level D: mean and variance."""
    return D / nu, D * sd * sd / nu ** 3


# ------------------------------------------------------------------ spares
def ebo(S, mu):
    """expected number of failures waiting for a part: sum_{k>S} (k-S) P(K=k)."""
    top = int(mu + 12 * math.sqrt(mu) + 30)
    return sum((k - S) * math.exp(-mu + k * math.log(mu) - math.lgamma(k + 1)) for k in range(S + 1, top))


def greedy_stock(mus, prices, budget):
    """add the spare with the largest EBO reduction per price until the budget is spent."""
    S = [0] * len(mus)
    spent = 0.0
    while True:
        best, bi = 0.0, None
        for i, mu in enumerate(mus):
            if spent + prices[i] > budget:
                continue
            gain = (ebo(S[i], mu) - ebo(S[i] + 1, mu)) / prices[i]
            if gain > best:
                best, bi = gain, i
        if bi is None:
            return S, spent
        S[bi] += 1
        spent += prices[bi]


# ------------------------------------------------------------------ ageing
def ols_line(t, y):
    n = len(t)
    tb, yb = sum(t) / n, sum(y) / n
    sxx = sum((x - tb) ** 2 for x in t)
    b = sum((x - tb) * (v - yb) for x, v in zip(t, y)) / sxx
    a = yb - b * tb
    res = [v - (a + b * x) for x, v in zip(t, y)]
    s2 = sum(r * r for r in res) / (n - 2)
    return a, b, s2, tb, sxx


# ------------------------------------------------------------------ staffing
def p_at_least(n, m, p_present):
    """P(at least m of n independent persons present), each present with probability p_present."""
    return sum(math.comb(n, k) * p_present ** k * (1 - p_present) ** (n - k) for k in range(m, n + 1))


def min_headcount(m, p_absent, target, nmax=200):
    for n in range(m, nmax):
        if p_at_least(n, m, 1 - p_absent) >= target:
            return n
    return None


def forget(P0, tau, t):
    return P0 * math.exp(-t / tau)


def refresher_interval(P0, floor, tau):
    return tau * math.log(P0 / floor)


# ------------------------------------------------------------------ records
def mle_rate(n, T):
    return n / T


def chi2_upper(n, T, conf):
    from scipy.stats import chi2
    return chi2.ppf(conf, 2 * n + 2) / (2 * T)


def chi2_lower(n, T, conf):
    from scipy.stats import chi2
    return 0.0 if n == 0 else chi2.ppf(1 - conf, 2 * n) / (2 * T)


# ------------------------------------------------------------------ joint-state simulation and supply weeks
def simulate_lines(lams, mus, crews, order, lines, days, rng):
    """time fraction with every unit of each line up, from the event list itself (same chain as chain_generator)."""
    n = len(lams)
    t, up = 0.0, [True] * n
    tl = {k: 0.0 for k in lines}
    while t < days:
        failed = [i for i in order if not up[i]][:crews]
        ev = [(lams[i], i, True) for i in range(n) if up[i]] + [(mus[i], i, False) for i in failed]
        tot = sum(x[0] for x in ev)
        dt = min(rng.expovariate(tot), days - t)
        for k, us in lines.items():
            if all(up[i] for i in us):
                tl[k] += dt
        t += dt
        if t >= days:
            break
        u, acc = rng.random() * tot, 0.0
        for rate, i, failing in ev:
            acc += rate
            if u <= acc:
                up[i] = not failing
                break
    return {k: v / days for k, v in tl.items()}


def weeks_without_supply(rng, weeks, plan_w, q_u, q_partner, aligned):
    """one simulated year: weeks in which the reactor (planned or unplanned) and the partner are both down."""
    partner = [rng.random() < q_partner for _ in range(weeks)]
    k = int(plan_w) + (1 if rng.random() < plan_w - int(plan_w) else 0)
    pool = [w for w in range(weeks) if not partner[w]] if aligned else list(range(weeks))
    planned = set(rng.sample(pool, min(k, len(pool))))
    dead = 0
    for w in range(weeks):
        down = (w in planned) or (rng.random() < q_u)
        dead += down and partner[w]
    return dead
