"""Chapter 38 model: reliability mathematics and fault/event-tree machinery.

Pure functions (no register access): component reliability, repairable and
standby unavailability, structure and common-cause formulas, a small fault-tree
engine (MOCUS minimal cut sets, rare-event, min-cut upper bound, exact
quantification two ways, importance measures), lognormal and gamma helpers,
Monte Carlo propagation, event-tree frequencies. Teaching code, not a
qualified PSA tool.

A fault tree is a dict  gate -> (op, [children])  where op is "AND", "OR" or
"VOT:k" (the gate is true when at least k children are true). Any name that is
not a key of the dict is a basic event.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

# ------------------------------------------------------------ 1  components


def r_exp(t, lam):
    """Reliability of a constant-hazard component: R = exp(-lam t)."""
    return np.exp(-lam * np.asarray(t, dtype=float))


def weibull_r(t, eta, k):
    """Weibull reliability exp(-(t/eta)^k)."""
    return np.exp(-(np.asarray(t, dtype=float) / eta) ** k)


def weibull_h(t, eta, k):
    """Weibull hazard (k/eta)(t/eta)^(k-1)."""
    t = np.asarray(t, dtype=float)
    return (k / eta) * (t / eta) ** (k - 1.0)


def weibull_mean(eta, k):
    """Mean time to failure eta Gamma(1 + 1/k)."""
    return eta * math.gamma(1.0 + 1.0 / k)


def weibull_quantile(p, eta, k):
    """Time by which a fraction p has failed."""
    return eta * (-math.log(1.0 - p)) ** (1.0 / k)


def bathtub_h(t, p):
    """Sum of an infant-mortality Weibull hazard (k<1, weight w), a constant
    hazard and a wear-out Weibull hazard (k>1)."""
    t = np.asarray(t, dtype=float)
    return (p["infant_w"] * weibull_h(t, p["infant_eta_h"], p["infant_k"])
            + p["flat_per_h"] + weibull_h(t, p["wear_eta_h"], p["wear_k"]))


def mean_from_r(r_func, t_max, n=200001):
    """MTTF = integral of R(t) dt by the trapezoid rule on [0, t_max]."""
    t = np.linspace(0.0, t_max, n)
    return float(np.trapezoid(r_func(t), t))


def conditional_failure(t0, dt, r_func):
    """P(fail in (t0, t0+dt] | alive at t0) = 1 - R(t0+dt)/R(t0)."""
    return 1.0 - float(r_func(t0 + dt)) / float(r_func(t0))


# ------------------------------------------------------------ 2  repairable


def avail_ss(mtbf, mttr):
    """Steady-state availability MTBF/(MTBF+MTTR)."""
    return mtbf / (mtbf + mttr)


def two_state_unavail(t, lam, mu):
    """Unavailability at time t of a repairable unit, up at t = 0."""
    t = np.asarray(t, dtype=float)
    s = lam + mu
    return lam / s * (1.0 - np.exp(-s * t))


def two_state_unavail_mean(t, lam, mu):
    """Mean unavailability over [0, t] (time average)."""
    s = lam + mu
    return lam / s * (1.0 - (1.0 - math.exp(-s * t)) / (s * t))


def simulate_downtime(lam, mu, t_end, n, rng):
    """Mean fraction of [0, t_end] spent down, over n independent units each
    simulated as alternating exponential up and down periods; returns the mean
    and its standard error."""
    frac = np.empty(n)
    for i in range(n):
        t, down, up = 0.0, 0.0, True
        while t < t_end:
            dur = rng.exponential(1.0 / (lam if up else mu))
            dur = min(dur, t_end - t)
            if not up:
                down += dur
            t += dur
            up = not up
        frac[i] = down / t_end
    return float(frac.mean()), float(frac.std(ddof=1) / math.sqrt(n))


def birth_death_state(lam, mu, n_units, crews, t=None):
    """Probability vector over 0..n failed units of n identical repairable
    units sharing `crews` repair crews. Steady state if t is None, else the
    transient from all-up (matrix exponential)."""
    from scipy.linalg import expm
    q = np.zeros((n_units + 1, n_units + 1))
    for j in range(n_units):
        q[j, j + 1] = (n_units - j) * lam
        q[j + 1, j] = min(j + 1, crews) * mu
    for j in range(n_units + 1):
        q[j, j] = -q[j].sum()
    if t is not None:
        p0 = np.zeros(n_units + 1)
        p0[0] = 1.0
        return p0 @ expm(q * t)
    a = np.vstack([q.T[:-1], np.ones(n_units + 1)])
    b = np.zeros(n_units + 1)
    b[-1] = 1.0
    return np.linalg.solve(a, b)


# ------------------------------------------------------------ 3  standby


def q_mean_periodic(lam, T):
    """Exact mean unavailability of a standby unit tested every T hours,
    tests perfect and instantaneous: 1 - (1 - exp(-lam T))/(lam T)."""
    x = lam * T
    return 1.0 + math.expm1(-x) / x


def q_mean_approx(lam, T):
    """Small-lam T form: lam T / 2."""
    return lam * T / 2.0


def u_standby(lam, T, t_test, mttr=0.0):
    """Mean unavailability with test downtime and repair after a found
    failure: lam T/2 (hidden failure) + t_test/T (unit out for testing)
    + lam mttr (unit out for repair)."""
    return lam * T / 2.0 + t_test / T + lam * mttr


def t_opt(lam, t_test):
    """Test interval minimising lam T/2 + t_test/T."""
    return math.sqrt(2.0 * t_test / lam)


def sample_hidden_unavail(lam, T, n, rng):
    """Monte Carlo: fraction of one test period spent failed, mean and se."""
    x = rng.exponential(1.0 / lam, size=n)
    frac = np.clip(T - x, 0.0, None) / T
    return float(frac.mean()), float(frac.std(ddof=1) / math.sqrt(n))


# ------------------------------------------------------------ 4  structure


def kofn_fail(q, n, k):
    """Probability that a k-out-of-n system fails (fewer than k of n
    independent units work), each unit failing with probability q."""
    return sum(math.comb(n, j) * q ** j * (1 - q) ** (n - j)
               for j in range(n - k + 1, n + 1))


def parallel_fail(q, n):
    """n independent units in parallel (1-out-of-n): all must fail."""
    return q ** n


def beta_parallel(q, n, beta):
    """Chapter 5's beta-factor form for n identical parallel units:
    ((1 - beta) q)^n + beta q."""
    return ((1.0 - beta) * q) ** n + beta * q


def mgl3(qt, beta, gamma):
    """Basic-event probabilities of a three-train group in the multiple Greek
    letter form: Q1 single, Q2 for each pair, Q3 for all three."""
    return ((1 - beta) * qt, 0.5 * beta * (1 - gamma) * qt, beta * gamma * qt)


def two_of_three_fail_mgl(qt, beta, gamma):
    """Rare-event failure probability of a 2-out-of-3 success system."""
    q1, q2, q3 = mgl3(qt, beta, gamma)
    return 3 * q1 * q1 + 3 * q2 + q3


# ------------------------------------------------------------ 5  fault trees


def is_gate(tree, name):
    return name in tree


def events(tree, top):
    """Sorted basic events reachable from top."""
    seen, out, stack = set(), set(), [top]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x in tree:
            stack.extend(tree[x][1])
        else:
            out.add(x)
    return sorted(out)


def _absorb(sets):
    """Remove every set that contains another set (Boolean absorption)."""
    uniq = sorted({frozenset(s) for s in sets}, key=lambda s: (len(s), sorted(s)))
    keep = []
    for s in uniq:
        if not any(k <= s for k in keep):
            keep.append(s)
    return keep


def mocus(tree, top, house=None):
    """Minimal cut sets by the MOCUS top-down expansion. `house` maps a basic
    event to True (always occurred: removed from every cut set) or False
    (impossible: every cut set containing it is dropped)."""
    house = house or {}
    work = [frozenset([top])]
    done = []
    while work:
        cs = work.pop()
        g = next((x for x in sorted(cs) if x in tree), None)
        if g is None:
            done.append(cs)
            continue
        rest = cs - {g}
        op, kids = tree[g]
        if op == "AND":
            work.append(rest | frozenset(kids))
        elif op == "OR":
            for c in kids:
                work.append(rest | {c})
        elif op.startswith("VOT:"):
            k = int(op.split(":")[1])
            for combo in itertools.combinations(kids, k):
                work.append(rest | frozenset(combo))
        else:
            raise ValueError(op)
        if len(work) > 200000:
            raise RuntimeError("cut-set expansion too large")
        work = _absorb(work) if len(work) > 4000 else work
    out = []
    for cs in done:
        if any(house.get(e) is False for e in cs):
            continue
        out.append(frozenset(e for e in cs if house.get(e) is not True))
    return _absorb(out)


def p_cut(cs, p):
    return math.prod(p[e] for e in cs)


def rare_event(mcs, p):
    """Sum of cut-set probabilities (upper bound, rare-event approximation)."""
    return sum(p_cut(c, p) for c in mcs)


def mcub(mcs, p):
    """Min-cut upper bound 1 - prod(1 - P(cut))."""
    return 1.0 - math.prod(1.0 - p_cut(c, p) for c in mcs)


def exact_mcs(mcs, p):
    """Exact probability of the union of the cut sets by Shannon expansion on
    the most frequent event (works on the cut-set list, not on the gates)."""
    mcs = [frozenset(c) for c in mcs]
    if not mcs:
        return 0.0
    if any(len(c) == 0 for c in mcs):
        return 1.0
    count = {}
    for c in mcs:
        for e in c:
            count[e] = count.get(e, 0) + 1
    x = max(sorted(count), key=lambda e: count[e])
    with_x = _absorb([c - {x} for c in mcs])
    without = _absorb([c for c in mcs if x not in c])
    return p[x] * exact_mcs(with_x, p) + (1.0 - p[x]) * exact_mcs(without, p)


def inclusion_exclusion(mcs, p, max_terms=20):
    """Exact union probability by inclusion-exclusion over subsets of cut
    sets (only for a short list; shows the alternating terms)."""
    if len(mcs) > max_terms:
        raise ValueError("too many cut sets for inclusion-exclusion")
    total, terms = 0.0, []
    for r in range(1, len(mcs) + 1):
        s = 0.0
        for sub in itertools.combinations(mcs, r):
            u = frozenset().union(*sub)
            s += p_cut(u, p)
        terms.append(s)
        total += (-1) ** (r + 1) * s
    return total, terms


def exact_enum(tree, top, p, house=None):
    """Exact top-event probability by enumerating every state of every basic
    event and evaluating the gates directly (no cut sets). Independent of
    mocus/exact_mcs in implementation; same model."""
    house = house or {}
    ev = [e for e in events(tree, top) if e not in house]
    n = len(ev)
    idx = np.arange(2 ** n, dtype=np.int64)
    state, weight = {}, np.ones(2 ** n)
    for e in house:
        state[e] = np.full(2 ** n, bool(house[e]))
    for j, e in enumerate(ev):
        bit = ((idx >> j) & 1).astype(bool)
        state[e] = bit
        weight = weight * np.where(bit, p[e], 1.0 - p[e])
    memo = {}

    def val(x):
        if x in state:
            return state[x]
        if x in memo:
            return memo[x]
        op, kids = tree[x]
        arr = [val(c) for c in kids]
        if op == "AND":
            r = np.logical_and.reduce(arr)
        elif op == "OR":
            r = np.logical_or.reduce(arr)
        else:
            k = int(op.split(":")[1])
            r = np.sum(np.array(arr, dtype=np.int8), axis=0) >= k
        memo[x] = r
        return r

    return float(weight[val(top)].sum())


def importance(mcs, p, names=None):
    """Importance measures from the exact cut-set union probability.
    Returns {event: dict(B=Birnbaum, FV, RAW, RRW, CR=criticality)}.
    NOTE: CR = (up - dn) p / base is algebraically IDENTICAL to FV for every
    event (multilinearity: base - dn = p (up - dn)); it is not a fifth
    measure and must never be printed as one."""
    names = names or sorted({e for c in mcs for e in c})
    base = exact_mcs(mcs, p)
    out = {}
    for e in names:
        p1, p0 = dict(p), dict(p)
        p1[e], p0[e] = 1.0, 0.0
        up, dn = exact_mcs(mcs, p1), exact_mcs(mcs, p0)
        out[e] = dict(P=p[e], B=up - dn, FV=(base - dn) / base, RAW=up / base,
                      RRW=(base / dn) if dn > 0 else math.inf,
                      CR=(up - dn) * p[e] / base)
    return base, out


def fv_cutset(mcs, p, e):
    """Fussell-Vesely from the rare-event cut-set sum."""
    tot = rare_event(mcs, p)
    return sum(p_cut(c, p) for c in mcs if e in c) / tot


# ------------------------------------------------------------ 6  event tree


def sequence_frequencies(f_ie, branch_probs):
    """Frequency of every path through a list of binary functional events.
    branch_probs[i] = failure probability of event i given the path so far is
    given by a callable or number. Returns list of (path tuple of 0/1, f)."""
    out = []
    for path in itertools.product((0, 1), repeat=len(branch_probs)):
        f = f_ie
        for i, fail in enumerate(path):
            q = branch_probs[i]
            q = q(path[:i]) if callable(q) else q
            f *= q if fail else 1.0 - q
        out.append((path, f))
    return out


# ------------------------------------------------------------ 7  distributions


def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


Z95 = 1.6448536269514722


def lognormal_from_mean_ef(mean, ef):
    """(mu, sigma) of ln X for a lognormal with the given MEAN and error
    factor EF = 95th percentile / median = exp(1.645 sigma)."""
    sigma = math.log(ef) / Z95
    mu = math.log(mean) - sigma ** 2 / 2.0
    return mu, sigma


def lognormal_quantile(p, mu, sigma):
    from scipy.stats import norm
    return math.exp(mu + sigma * float(norm.ppf(p)))


def hep_time(t_avail, median, sigma, p_exec):
    """Human error probability: response time lognormal (median, sigma of
    ln t) exceeds the available time, or the action is mis-executed."""
    p_late = 1.0 - norm_cdf((math.log(t_avail) - math.log(median)) / sigma)
    return p_late + p_exec - p_late * p_exec, p_late


# ------------------------------------------------------------ 8  Bayes


def gamma_update(alpha, beta, n, t):
    """Gamma(alpha, beta) prior on a Poisson rate, n events in exposure t."""
    return alpha + n, beta + t


def gamma_ppf(q, alpha, beta):
    from scipy.stats import gamma
    return float(gamma.ppf(q, alpha, scale=1.0 / beta))


def beta_ppf(q, a, b):
    from scipy.stats import beta
    return float(beta.ppf(q, a, b))


def predictive_reliability(alpha, beta, t):
    """E[exp(-lam t)] for lam ~ Gamma(alpha, beta): (beta/(beta+t))^alpha."""
    return (beta / (beta + t)) ** alpha


def grid_posterior_mean(alpha, beta, n, t, lam_max, m=400001):
    """Posterior mean of the rate by numerical integration of prior x
    likelihood on a grid (independent of the conjugate algebra)."""
    lam = np.linspace(lam_max / m, lam_max, m)
    logp = ((alpha - 1) * np.log(lam) - beta * lam
            + n * np.log(lam) - lam * t)
    w = np.exp(logp - logp.max())
    return float(np.trapezoid(lam * w, lam) / np.trapezoid(w, lam))


# ------------------------------------------------------------ 9  Monte Carlo


def sample_lognormal(mean, ef, n, rng):
    mu, s = lognormal_from_mean_ef(mean, ef)
    return np.exp(rng.normal(mu, s, size=n))


def mc_rare_event(mcs, means, efs, n, rng, groups=None, cap=1.0):
    """Propagate lognormal uncertainty through the rare-event sum of the cut
    sets. `groups` maps event -> group name: events of one group share ONE
    sample (state-of-knowledge correlation). Returns the vector of samples
    of the top-event probability (each input capped at `cap`)."""
    groups = groups or {}
    draws = {}
    for e in sorted({e for c in mcs for e in c}):
        key = groups.get(e, e)
        if key not in draws:
            draws[key] = np.minimum(sample_lognormal(means[e], efs[e], n, rng), cap)
    top = np.zeros(n)
    for c in mcs:
        term = np.ones(n)
        for e in c:
            term = term * draws[groups.get(e, e)]
        top += term
    return top


def summarize(x):
    """mean, standard error of the mean, 5th, 50th, 95th percentile."""
    x = np.asarray(x)
    return (float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x))),
            float(np.percentile(x, 5)), float(np.percentile(x, 50)),
            float(np.percentile(x, 95)))
