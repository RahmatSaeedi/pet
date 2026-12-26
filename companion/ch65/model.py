r"""Chapter 65 model: arithmetic of verification, commissioning and readiness.  Pure functions with
hand-checkable closed forms (used by companion/tests/test_ch65_model.py).  The critical-path routine is
Chapter 62's (linked, not rebuilt) and the exact binomial bound is Chapter 64's.  Every number that enters
comes from the register group ready65 (tag c, A-1280 ... A-1294).  No standard value is stored.
Raw strings only."""
from __future__ import annotations

import itertools
import math
import random
from math import erfc, exp, log, sqrt

from homayoun.chapters import load

m62 = load(62, "model")
m64 = load(64, "model")

cpm = m62.cpm
critical_names = m62.critical_names
cp_upper = m64.cp_upper
zero_fail_bound = m64.zero_fail_bound
n_for_bound = m64.n_for_bound


def Phi(x: float) -> float:
    return 0.5 * erfc(-x / sqrt(2.0))


# ------------------------------------------------------------------ stages and system levels
def closure(needs: dict, node: str) -> set:
    """All milestones that must hold before `node` (transitive prerequisites)."""
    out, stack = set(), list(needs.get(node, []))
    while stack:
        p = stack.pop()
        if p not in out:
            out.add(p)
            stack.extend(needs.get(p, []))
    return out


def levels(ids, supplies) -> dict:
    """Level of each system: 0 if nothing supplies it, else 1 + the highest level among suppliers."""
    sup = {i: [a for a, b in supplies if b == i] for i in ids}
    lv = {}

    def f(i):
        if i not in lv:
            lv[i] = 0 if not sup[i] else 1 + max(f(j) for j in sup[i])
        return lv[i]

    for i in ids:
        f(i)
    return lv


# ------------------------------------------------------------------ evidence coverage
def p_verified(items_of_req, e: dict) -> float:
    """P(at least one evidence item of the requirement is valid), items independent."""
    return 1.0 - math.prod(e[t] for t in items_of_req)


def p_verified_shared(items_of_req, e: dict, q_shared: float) -> float:
    """Mixture: with probability q_shared one shared condition (baseline, instrument) invalidates all."""
    return (1.0 - q_shared) * p_verified(items_of_req, e)


# ------------------------------------------------------------------ evidence ages
def p_valid(rate: float, age_weeks: float) -> float:
    """P(no invalidating change during the age of the evidence): Poisson changes at `rate` per week."""
    return exp(-rate * age_weeks)


def lane_ages(order, dur_days, ready_week):
    """Single test lane: tests run in `order`, the last one ends at the readiness date.
    Returns {system: age in weeks at the readiness date}."""
    ages, after = {}, 0.0
    for s in reversed(order):
        ages[s] = after / 5.0            # working days -> weeks (5 days)
        after += dur_days[s]
    return ages


def expected_invalid(order, rate, dur_days, ready_week=None) -> float:
    ages = lane_ages(order, dur_days, ready_week)
    return sum(1.0 - p_valid(rate[s], ages[s]) for s in order)


def best_order_bruteforce(systems, rate, dur_days):
    best, bo = 1e99, None
    for o in itertools.permutations(systems):
        v = expected_invalid(o, rate, dur_days)
        if v < best - 1e-15:
            best, bo = v, o
    return bo, best


def smith_order(systems, rate, dur_days):
    """Exchange argument: ascending r/d, so that high-change systems are tested last."""
    return sorted(systems, key=lambda s: rate[s] / dur_days[s])


# ------------------------------------------------------------------ runs of successes
def p_pass_run(p_fail: float, n: int) -> float:
    """P(n consecutive batches all pass)."""
    return (1.0 - p_fail) ** n


def expected_batches_to_run(p_fail: float, n: int) -> float:
    """Expected number of batches until n successes in a row appear for the first time
    (restart after each failure): (1 - s^n) / (p s^n), s = 1 - p."""
    s = 1.0 - p_fail
    return (1.0 - s ** n) / (p_fail * s ** n)


def expected_batches_markov(p_fail: float, n: int) -> float:
    """The same quantity from the linear system E_k = 1 + s E_{k+1} + p E_0, E_n = 0 (Gauss elimination)."""
    s = 1.0 - p_fail
    # unknowns E_0..E_{n-1}; row k: E_k - s E_{k+1} - p E_0 = 1  (E_n = 0)
    A = [[0.0] * n for _ in range(n)]
    b = [1.0] * n
    for k in range(n):
        A[k][k] += 1.0
        if k + 1 < n:
            A[k][k + 1] -= s
        A[k][0] -= p_fail
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(A[i][c] * x[c] for c in range(i + 1, n))) / A[i][i]
    return x[0]


def run_mc(p_fail: float, n: int, trials: int, seed: int):
    rng = random.Random(seed)
    tot = tot2 = 0.0
    for _ in range(trials):
        k = t = 0
        while k < n:
            t += 1
            k = k + 1 if rng.random() >= p_fail else 0
        tot += t
        tot2 += t * t
    mean = tot / trials
    var = (tot2 - trials * mean * mean) / (trials - 1)
    return mean, sqrt(var / trials)


def posterior_good(prior: float, pf_good: float, pf_poor: float, n: int) -> float:
    a = prior * (1 - pf_good) ** n
    b = (1 - prior) * (1 - pf_poor) ** n
    return a / (a + b)


def beta_posterior_mean(a: float, b: float, k_fail: int, n: int) -> float:
    return (a + k_fail) / (a + b + n)


# ------------------------------------------------------------------ retest loops
def expected_attempts(q: float) -> float:
    return 1.0 / (1.0 - q)


def expected_duration(d: float, q: float, rework_frac: float) -> float:
    """Test d days; each failure costs rework (rework_frac*d) and a repeat of the test."""
    return d + q / (1.0 - q) * (rework_frac * d + d)


def var_duration(d: float, q: float, rework_frac: float) -> float:
    """Number of failures F is geometric (mean q/(1-q), variance q/(1-q)^2); each costs c = (1+rf) d."""
    c = (1.0 + rework_frac) * d
    return c * c * q / (1.0 - q) ** 2


def sample_duration(rng, d, q, rework_frac, max_attempts):
    t = d
    k = 1
    while rng.random() < q and k < max_attempts:
        t += rework_frac * d + d
        k += 1
    return t


# ------------------------------------------------------------------ resource-limited schedule
# [start: list]
def chain_lengths(tasks) -> dict:
    """Longest chain that begins with each task, its own duration included (the last column of the lesson)."""
    res, L, _ = cpm(tasks)
    return {t[0]: L - res[t[0]]["LS"] for t in tasks}


def list_schedule(tasks, crews: int, priority=None, crew_names=None):
    """List scheduling of tasks (name, d, preds) on `crews` identical crews, one task at a time each.
    Rule: a free crew takes a READY task, never waits for a later one.  So among the tasks whose
    predecessors are scheduled, first the smallest possible start, then the largest priority.
    priority: dict name -> larger first; default: the longest chain that begins with the task.
    Tasks of zero duration, or not in crew_names, take no crew."""
    d = {t[0]: float(t[1]) for t in tasks}
    pred = {t[0]: list(t[2]) for t in tasks}
    pri = priority or chain_lengths(tasks)
    free = [0.0] * crews
    fin, start = {}, {}
    todo = set(d)
    while todo:
        best = None
        for n in todo:
            if any(p not in fin for p in pred[n]):
                continue
            t0 = max((fin[p] for p in pred[n]), default=0.0)
            no_crew = d[n] == 0.0 or (crew_names is not None and n not in crew_names)
            if not no_crew:
                t0 = max(t0, min(free))
            key = (t0, not no_crew, -pri[n], n)
            if best is None or key < best[0]:
                best = (key, n, t0, no_crew)
        _, n, t0, no_crew = best
        start[n], fin[n] = t0, t0 + d[n]
        if not no_crew:
            free[free.index(min(free))] = fin[n]
        todo.remove(n)
    return max(fin.values()), start, fin
# [end: list]


# ------------------------------------------------------------------ open-item flow
def flow_arrivals_expected(lam0, tau, k):
    """Expected new items in week k (k = 1, 2, ...)."""
    return lam0 * tau * (exp(-(k - 1) / tau) - exp(-k / tau))


def backlog_continuous(lam0, tau, cap, t):
    """N(t) = lam0 tau (1 - e^(-t/tau)) - cap t, valid while it is positive (closure at capacity)."""
    return lam0 * tau * (1.0 - exp(-t / tau)) - cap * t


def peak_time(lam0, tau, cap):
    return tau * log(lam0 / cap)


def peak_backlog(lam0, tau, cap):
    return tau * (lam0 - cap - cap * log(lam0 / cap))


def clearing_time(lam0, tau, cap):
    """Root of N(t) = 0 after the peak, by bisection."""
    lo = peak_time(lam0, tau, cap) + 1e-9
    hi = lam0 * tau / cap + 10 * tau
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if backlog_continuous(lam0, tau, cap, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def weekly_sim(arrivals, cap):
    """Backlog and closures week by week from observed arrivals: close min(cap, available)."""
    n = 0
    clo, bl = [], []
    for a in arrivals:
        x = min(cap, n + a)
        n = n + a - x
        clo.append(x)
        bl.append(n)
    return clo, bl


def fit_log_linear(arr):
    """Least squares of ln(a_k) on k over weeks with a_k > 0 (k = 1..).  Returns (lam0, tau, slope se)."""
    pts = [(k + 1.0, log(a)) for k, a in enumerate(arr) if a > 0]
    n = len(pts)
    xb = sum(p[0] for p in pts) / n
    yb = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - xb) ** 2 for p in pts)
    slope = sum((p[0] - xb) * (p[1] - yb) for p in pts) / sxx
    icpt = yb - slope * xb
    res = sum((p[1] - (icpt + slope * p[0])) ** 2 for p in pts)
    se = sqrt(res / (n - 2) / sxx) if n > 2 else float("nan")
    return icpt, slope, se


def _w(k, tau):
    """Share of the total discoveries that fall in week k: e^(-(k-1)/tau) - e^(-k/tau)."""
    return exp(-(k - 1) / tau) - exp(-k / tau)


def fit_poisson_rate(arr):
    """Maximum likelihood for a_k ~ Poisson(D w_k(tau)); returns (tau, D).  For a given tau the best D is
    sum(a)/sum(w); tau is found by golden-section search on the profile log-likelihood."""
    ks = range(1, len(arr) + 1)

    def prof(tau):
        w = [_w(k, tau) for k in ks]
        D = sum(arr) / sum(w)
        return sum(a * log(D * wk) - D * wk for a, wk in zip(arr, w)), D

    lo, hi = 0.5, 60.0
    g = (sqrt(5.0) - 1.0) / 2.0
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = prof(x1)[0], prof(x2)[0]
    for _ in range(120):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + g * (hi - lo)
            f2 = prof(x2)[0]
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - g * (hi - lo)
            f1 = prof(x1)[0]
    tau = 0.5 * (lo + hi)
    return tau, prof(tau)[1]


def tail_clear_week(arr_obs, cap, D, tau, horizon=80, cap_tail=None):
    """First week whose expected end-of-week backlog is below one half item, continuing from the observed
    weeks with expected arrivals D w_k(tau) and closure min(cap, available)."""
    clo, bl = weekly_sim(arr_obs, cap)
    n = float(bl[-1])
    k = len(arr_obs)
    ct = cap if cap_tail is None else cap_tail
    if n < 0.5:
        return k
    while k < horizon:
        k += 1
        a = D * _w(k, tau)
        x = min(ct, n + a)
        n = n + a - x
        if n < 0.5:
            return k
    return horizon


def realised_clear_week(arr, cap, cap_after=None, week_change=0):
    """First week after the peak at which the actual backlog is zero (arrivals as given); closure capacity
    is cap_after from week week_change + 1 on, when given."""
    n, bl = 0, []
    for k, a in enumerate(arr, 1):
        cp = cap_after if (cap_after is not None and k > week_change) else cap
        x = min(cp, n + a)
        n = n + a - x
        bl.append(n)
    pk = max(range(len(bl)), key=lambda i: bl[i])
    for i in range(pk, len(bl)):
        if bl[i] == 0:
            return i + 1
    return len(bl) + 1


def naive_clear_week(arr_obs, cap, last=3):
    """Linear extrapolation: current backlog over (capacity minus the mean of the last arrivals)."""
    clo, bl = weekly_sim(arr_obs, cap)
    a_bar = sum(arr_obs[-last:]) / last
    net = cap - a_bar
    if net <= 0:
        return 80.0
    return min(80.0, len(arr_obs) + bl[-1] / net)


def poisson_draw(rng, lam):
    L = exp(-lam)
    k, p = 0, 1.0
    while True:
        p *= rng.random()
        if p <= L:
            return k
        k += 1


# ------------------------------------------------------------------ readiness scoring
def weighted(w, s):
    return sum(a * b for a, b in zip(w, s))


def gated_go(w, s, gate_idx, gate_min, thr):
    return weighted(w, s) >= thr and all(s[i] >= gate_min for i in gate_idx)


def dirichlet_sample(rng, alpha):
    g = [rng.gammavariate(a, 1.0) for a in alpha]
    t = sum(g)
    return [x / t for x in g]


def p_go_random_weights(w, s, gate_idx, gate_min, thr, kappa, n, seed, gated):
    rng = random.Random(seed)
    alpha = [kappa * x for x in w]
    hits = 0
    for _ in range(n):
        ww = dirichlet_sample(rng, alpha)
        ok = weighted(ww, s) >= thr
        if gated:
            ok = ok and all(s[i] >= gate_min for i in gate_idx)
        hits += ok
    return hits / n


# ------------------------------------------------------------------ panel of raters
def p_panel_passes(true_score, thr, raters, sigma_noise, sigma_bias, shared_bias_sd=0.0, shared_bias_mean=0.0):
    """Panel mean of `raters` scores, each = true + own bias + noise.  Mean ~ N(true, s^2/raters) where
    s^2 = sigma_noise^2 + sigma_bias^2 (independent raters)."""
    se = sqrt((sigma_noise ** 2 + sigma_bias ** 2) / raters + shared_bias_sd ** 2)
    return 1.0 - Phi((thr - true_score - shared_bias_mean) / se)


def panel_mc(true_score, thr, raters, sigma_noise, sigma_bias, n, seed, shared=0.0, shared_mean=0.0):
    rng = random.Random(seed)
    hit = 0
    for _ in range(n):
        tot = 0.0
        sh = rng.gauss(shared_mean, shared) if shared else shared_mean
        for _r in range(raters):
            tot += true_score + rng.gauss(0, sigma_bias) + rng.gauss(0, sigma_noise)
        hit += (tot / raters + sh >= thr)
    p = hit / n
    return p, sqrt(p * (1 - p) / n)


# ------------------------------------------------------------------ decision
def wait_worth_it(p_now, p_after, loss_ratio_per_week, cycle_weeks):
    """Waiting one cycle is worth it when the gain in readiness exceeds loss_ratio*weeks."""
    return (p_after - p_now) > loss_ratio_per_week * cycle_weeks


def p_any_bite(ps):
    return 1.0 - math.prod(1.0 - p for p in ps)
