r"""Chapter 64 model: statistics of BUILT WORK (welds, concrete, installed dimensions) and of the records
that prove what was built.  Pure functions; every one has a hand-checkable closed form used by
companion/tests/test_ch64_model.py.  No regulatory value is stored or computed here: every number
that enters comes from the register group build64 (tag c, A-1260 ... A-1275).  Raw strings only."""
from __future__ import annotations

import math
import random
from math import comb, erfc, exp, lgamma, log, sqrt
from statistics import NormalDist

_N = NormalDist()


# ------------------------------------------------------------------ normal distribution
def Phi(x: float) -> float:
    """Standard normal cumulative distribution."""
    return 0.5 * erfc(-x / sqrt(2.0))


def zq(p: float) -> float:
    """Standard normal quantile (inverse of Phi)."""
    return _N.inv_cdf(p)


# ------------------------------------------------------------------ binomial and hypergeometric
def binom_pmf(k: int, n: int, p: float) -> float:
    return comb(n, k) * p ** k * (1.0 - p) ** (n - k)


def binom_cdf(k: int, n: int, p: float) -> float:
    """P(X <= k) for X binomial (n, p)."""
    return sum(binom_pmf(i, n, p) for i in range(0, k + 1))


# [start: cp]
def cp_upper(k: int, n: int, conf: float) -> float:
    """Exact (Clopper-Pearson) one-sided upper bound on a defect fraction.

    p after k defects among n independent items: the p at which
    P(X <= k) falls to 1 - conf."""
    if k >= n:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if binom_cdf(k, n, mid) > 1.0 - conf:
            lo = mid          # still too probable: the bound is larger
        else:
            hi = mid
    return 0.5 * (lo + hi)
# [end: cp]


def zero_fail_bound(n: int, conf: float) -> float:
    """Closed form of cp_upper for k = 0:  1 - (1 - conf)^(1/n)."""
    return 1.0 - (1.0 - conf) ** (1.0 / n)


def n_for_bound(p_bound: float, conf: float, c: int = 0) -> int:
    """Smallest n for which c or fewer defects in n items still bound the fraction by p_bound."""
    n = max(c + 1, 1)
    while binom_cdf(c, n, p_bound) > 1.0 - conf:
        n += 1
    return n


def hyper_p_none(N: int, M: int, n: int) -> float:
    """P(no defective among n drawn without replacement from N holding M defectives)."""
    if n > N - M:
        return 0.0
    return comb(N - M, n) / comb(N, n)


def hyper_cdf(k: int, N: int, M: int, n: int) -> float:
    return sum(comb(M, i) * comb(N - M, n - i) for i in range(0, k + 1) if n - i <= N - M) / comb(N, n)


def hyper_upper_M(N: int, n: int, k: int, conf: float) -> int:
    """Largest number M of defectives in a population of N for which k or fewer found in n is still
    not rejected at 1 - conf (an upper confidence bound on M)."""
    best = k
    for M in range(k, N + 1):
        if hyper_cdf(k, N, M, n) > 1.0 - conf:
            best = M
        else:
            break
    return best


# [start: detect]
def hyper_detect(N: int, D: int, n: int) -> float:
    """P(at least one of D defectives is drawn when n of N are drawn)."""
    return 1.0 - hyper_p_none(N, D, n)
# [end: detect]


# ------------------------------------------------------------------ qualification (Bayes on a test)
def pass_prob(p_fail: float, n: int) -> float:
    """P(n coupons all pass) when each fails independently with probability p_fail."""
    return (1.0 - p_fail) ** n


def posterior_competent(prior: float, p_good: float, p_poor: float, n: int) -> float:
    """P(competent | n coupons all passed) by Bayes' rule, two classes of welder."""
    a = prior * pass_prob(p_good, n)
    b = (1.0 - prior) * pass_prob(p_poor, n)
    return a / (a + b)


def passers_mean_rate(prior: float, p_good: float, p_poor: float, n: int) -> float:
    """Mean per-weld defect rate of the people who passed the test."""
    w = posterior_competent(prior, p_good, p_poor, n)
    return w * p_good + (1.0 - w) * p_poor


# ------------------------------------------------------------------ work at risk between hold points
# [start: risk]
def units_at_risk(h: int, p_catch: float) -> float:
    """Expected units built on a systematic error.

    It starts at a uniformly random unit of an interval of h units; a hold
    point at the end of each interval catches it with probability p_catch."""
    return (h + 1.0) / 2.0 + h * (1.0 - p_catch) / p_catch
# [end: risk]


def units_at_risk_mc(h: int, p_catch: float, n: int, seed: int):
    rng = random.Random(seed)
    tot = tot2 = 0.0
    for _ in range(n):
        u = rng.randint(1, h)
        units = h - u + 1
        while rng.random() > p_catch:
            units += h
        tot += units
        tot2 += units * units
    mean = tot / n
    var = tot2 / n - mean * mean
    return mean, sqrt(var / n)


# ------------------------------------------------------------------ sequential hold points
def escape_indep(ps) -> float:
    r = 1.0
    for p in ps:
        r *= 1.0 - p
    return r


def escape_cc(ps, q: float, factor: float) -> float:
    """Mixture model: with probability q a common condition holds and every stage catches only
    factor x its usual probability; otherwise stages are independent."""
    return (1.0 - q) * escape_indep(ps) + q * escape_indep([factor * p for p in ps])


def escape_avg_first(ps, q: float, factor: float) -> float:
    """The mistake: average each p over the condition first, then multiply."""
    return escape_indep([(1.0 - q) * p + q * factor * p for p in ps])


def stages_needed(p: float, target: float) -> int:
    return math.ceil(log(target) / log(1.0 - p))


# ------------------------------------------------------------------ probability of detection and flaws
def pod_lognormal(a: float, a50: float, s: float) -> float:
    """POD(a) = Phi((ln a - ln a50) / s)."""
    if a <= 0.0:
        return 0.0
    return Phi((log(a) - log(a50)) / s)


def a_at_pod(a50: float, s: float, pod: float) -> float:
    return a50 * exp(zq(pod) * s)


# [start: survive]
def survivors_closed(mu_x: float, s_x: float, a50: float, s: float) -> float:
    """Fraction of flaws that survive one inspection.

    ln(size) ~ N(mu_x, s_x^2), POD lognormal:
    1 - Phi((mu_x - ln a50) / sqrt(s_x^2 + s^2))."""
    return 1.0 - Phi((mu_x - log(a50)) / sqrt(s_x ** 2 + s ** 2))
# [end: survive]


def simpson(f, a: float, b: float, n: int = 2000) -> float:
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


def normal_pdf(x: float, mu: float, s: float) -> float:
    return exp(-0.5 * ((x - mu) / s) ** 2) / (s * sqrt(2.0 * math.pi))


def survivors_numeric(mu_x, s_x, a50, s, x_lo=None, x_hi=None, n=4000):
    """The same integral by Simpson's rule over x = ln a (optionally only flaws with ln a >= x_lo)."""
    lo = mu_x - 9.0 * s_x if x_lo is None else x_lo
    hi = mu_x + 9.0 * s_x if x_hi is None else x_hi
    f = lambda x: normal_pdf(x, mu_x, s_x) * (1.0 - Phi((x - log(a50)) / s))
    return simpson(f, lo, hi, n)


def size_tail(mu_x: float, s_x: float, a_c: float) -> float:
    """P(size > a_c) for lognormal sizes."""
    return 1.0 - Phi((log(a_c) - mu_x) / s_x)


def escape_two_methods(mu_x, s_x, a50_1, s1, a50_2, s2, n=4000):
    """E over true size of (1-POD1)(1-POD2) when the two methods' detectabilities are independent
    GIVEN the size (different physics).  One-dimensional integral over x = ln a."""
    lo, hi = mu_x - 9.0 * s_x, mu_x + 9.0 * s_x
    f = lambda x: normal_pdf(x, mu_x, s_x) * (1.0 - Phi((x - log(a50_1)) / s1)) * (1.0 - Phi((x - log(a50_2)) / s2))
    return simpson(f, lo, hi, n)


# [start: repeat]
def escape_repeat_shared(mu_x, s_x, a50, s_e, s_h, n_x=1200, n_h=400):
    """Repeat of the SAME method.

    The hidden detectability factor h ~ N(0, s_h^2) is shared by both
    looks; only the noise (s_e) is fresh.  Given x and h one look misses
    with probability 1 - Phi((x + h - ln a50)/s_e), two looks with its
    square.  Integrated over x and h."""
    lo, hi = mu_x - 9.0 * s_x, mu_x + 9.0 * s_x

    def inner(x):
        def g(h):
            miss = 1.0 - Phi((x + h - log(a50)) / s_e)
            return normal_pdf(h, 0.0, s_h) * miss ** 2
        return simpson(g, -9.0 * s_h, 9.0 * s_h, n_h)

    f = lambda x: normal_pdf(x, mu_x, s_x) * inner(x)
    return simpson(f, lo, hi, n_x)
# [end: repeat]


def escape_repeat_naive(mu_x, s_x, a50, s, n=4000):
    """The naive repeat: look two is independent of look one given the size, marginal POD has total spread s."""
    lo, hi = mu_x - 9.0 * s_x, mu_x + 9.0 * s_x
    f = lambda x: normal_pdf(x, mu_x, s_x) * (1.0 - Phi((x - log(a50)) / s)) ** 2
    return simpson(f, lo, hi, n)


def escape_mc(mu_x, s_x, a50_1, s_e1, s_h1, a50_2, s_e2, s_h2, n, seed):
    """Monte Carlo of three designs on the same sampled flaws: repeat (shared h), second method (own h),
    and the naive product.  Returns (repeat, se), (second, se)."""
    rng = random.Random(seed)
    r_hits = s_hits = 0
    for _ in range(n):
        x = rng.gauss(mu_x, s_x)
        h1 = rng.gauss(0.0, s_h1)
        h2 = rng.gauss(0.0, s_h2)
        miss1 = rng.gauss(x + h1, s_e1) < log(a50_1)
        miss1b = rng.gauss(x + h1, s_e1) < log(a50_1)
        miss2 = rng.gauss(x + h2, s_e2) < log(a50_2)
        if miss1 and miss1b:
            r_hits += 1
        if miss1 and miss2:
            s_hits += 1
    p_r, p_s = r_hits / n, s_hits / n
    return (p_r, sqrt(p_r * (1 - p_r) / n)), (p_s, sqrt(p_s * (1 - p_s) / n))


# ------------------------------------------------------------------ characteristic strength
def k_known_sigma(p: float, conf: float, n: int) -> float:
    """Factor k so that  x_mean_n - k sigma  lies below the p-fractile of the population with
    probability conf, sigma known:  k = z_(1-p) + z_conf / sqrt(n)."""
    return zq(1.0 - p) + zq(conf) / sqrt(n)


def k_unknown_sigma(p: float, conf: float, n: int) -> float:
    """Same with sigma estimated by the sample standard deviation: k = t'_(conf; n-1, z_(1-p) sqrt n) / sqrt n
    from the noncentral t distribution (derived in the lesson)."""
    from scipy.stats import nct
    return float(nct.ppf(conf, n - 1, zq(1.0 - p) * sqrt(n)) / sqrt(n))


def k_unknown_sigma_mc(p, conf, n, k, trials, seed):
    """Fraction of trials in which x_mean - k s lies below the true p-fractile: should be conf."""
    rng = random.Random(seed)
    x_p = -zq(1.0 - p)          # fractile of N(0, 1)
    hit = 0
    for _ in range(trials):
        xs = [rng.gauss(0.0, 1.0) for _ in range(n)]
        m = sum(xs) / n
        s = sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
        if m - k * s <= x_p:
            hit += 1
    f = hit / trials
    return f, sqrt(f * (1 - f) / trials)


# [start: margin]
def required_margin_sigmas(p, conf, power, n) -> float:
    """(mean needed over f_ck) / sigma for n results to pass the rule.

    mean_n >= f_ck + k sigma with probability `power`:
    z_(1-p) + (z_conf + z_power)/sqrt(n)."""
    return zq(1.0 - p) + (zq(conf) + zq(power)) / sqrt(n)
# [end: margin]


def accept_prob(mean_over_fck_sigma: float, p: float, conf: float, n: int) -> float:
    """P(mean_n >= f_ck + k sigma) for a population whose mean sits mean_over_fck_sigma sigmas above f_ck."""
    k = k_known_sigma(p, conf, n)
    return 1.0 - Phi((k - mean_over_fck_sigma) * sqrt(n))


def fraction_below(mean_margin: float, sigma_true: float) -> float:
    """Fraction of the population below f_ck when the mean sits mean_margin above it."""
    return Phi(-mean_margin / sigma_true)


# ------------------------------------------------------------------ measurement and guard band
def p_out(T: float, s_p: float) -> float:
    return 2.0 * Phi(-T / s_p)


def accept_probs(T: float, s_p: float, s_m: float, A: float):
    """Process x ~ N(0, s_p^2), measurement y = x + e, e ~ N(0, s_m^2).  Accept when |y| <= A.
    Returns (P(accept), P(accept and truly out), P(reject and truly in))."""
    def acc(x):
        return Phi((A - x) / s_m) - Phi((-A - x) / s_m)
    f_all = lambda x: normal_pdf(x, 0.0, s_p) * acc(x)
    f_out = lambda x: normal_pdf(x, 0.0, s_p) * acc(x)
    lim = 9.0 * s_p
    p_acc = simpson(f_all, -lim, lim, 6000)
    p_acc_out = simpson(f_out, -lim, -T, 3000) + simpson(f_out, T, lim, 3000)
    p_rej_in = simpson(lambda x: normal_pdf(x, 0.0, s_p) * (1.0 - acc(x)), -T, T, 4000)
    return p_acc, p_acc_out, p_rej_in


# ------------------------------------------------------------------ traceability and records
# [start: chain]
def chain_intact(L: int, e: float) -> float:
    return (1.0 - e) ** L
# [end: chain]


def complete_file(q: float, m: int) -> float:
    return q ** m


def beta_params(mean: float, rho: float):
    """Beta(a, b) with mean `mean` and intra-class correlation rho = 1/(a+b+1)."""
    s = 1.0 / rho - 1.0
    return mean * s, (1.0 - mean) * s


def log_beta(a, b):
    return lgamma(a) + lgamma(b) - lgamma(a + b)


def bb_p_none_incomplete(n: int, pi_inc: float, rho: float) -> float:
    """P(no incomplete file among n audited) when files are incomplete with marginal probability pi_inc and
    intra-class correlation rho (beta-binomial).  rho = 0 gives (1 - pi)^n."""
    if rho <= 0.0:
        return (1.0 - pi_inc) ** n
    a, b = beta_params(pi_inc, rho)
    return exp(log_beta(a, b + n) - log_beta(a, b))


def bb_p_all_complete(N: int, pi_inc: float, rho: float) -> float:
    return bb_p_none_incomplete(N, pi_inc, rho)


def audit_n_for_detection(pi_inc: float, rho: float, target: float, nmax: int = 100000) -> int:
    n = 1
    while 1.0 - bb_p_none_incomplete(n, pi_inc, rho) < target:
        n += 1
        if n > nmax:
            return -1
    return n


# ------------------------------------------------------------------ p chart
def p_limits(pbar: float, n: int, k: float = 3.0):
    s = sqrt(pbar * (1.0 - pbar) / n)
    return max(0.0, pbar - k * s), pbar + k * s


def exceed_prob_upper(p: float, n: int, ucl_frac: float) -> float:
    """P(X/n > ucl_frac) for X binomial (n, p): exact signal probability on the upper side."""
    kmax = math.floor(ucl_frac * n)
    return 1.0 - binom_cdf(kmax, n, p)


def below_prob(p: float, n: int, lcl_frac: float) -> float:
    kmin = math.ceil(lcl_frac * n) - 1
    return binom_cdf(kmin, n, p) if kmin >= 0 else 0.0


def signal_prob(p: float, n: int, lcl: float, ucl: float) -> float:
    return exceed_prob_upper(p, n, ucl) + below_prob(p, n, lcl)


def bb_signal_prob_mc(pbar, rho, n, lcl, ucl, trials, seed):
    """Signal probability per period when the in-control rate itself wanders (beta) with correlation rho."""
    rng = random.Random(seed)
    a, b = beta_params(pbar, rho)
    hit = 0
    for _ in range(trials):
        p = rng.betavariate(a, b)
        x = sum(1 for _ in range(n) if rng.random() < p) / n
        if x > ucl or x < lcl:
            hit += 1
    f = hit / trials
    return f, sqrt(f * (1 - f) / trials)


# ------------------------------------------------------------------ rework propagation (quantities)
def repair_attempts(s: float) -> float:
    """Expected attempts per defect when each attempt fails its re-test with probability s: 1/(1-s)."""
    return 1.0 / (1.0 - s)


def rework_counts(N: int, p: float, s: float, adj: int, w_kg: float):
    """Quantities when every defective item of a lot of N (defect fraction p) is found and repaired:
    D defects, expected repair attempts, re-tests (each attempt re-tests the item and its adj neighbours),
    weld metal removed and redeposited (w_kg per attempt)."""
    D = N * p
    att = D * repair_attempts(s)
    return {"D": D, "attempts": att, "retests": att * (1 + adj), "metal_kg": att * w_kg}


def rework_mc(N, p, s, adj, w_kg, n, seed):
    rng = random.Random(seed)
    tot = tot2 = 0.0
    for _ in range(n):
        D = sum(1 for _ in range(N) if rng.random() < p)
        att = 0
        for _ in range(D):
            att += 1
            while rng.random() < s:
                att += 1
        rt = att * (1 + adj)
        tot += rt
        tot2 += rt * rt
    mean = tot / n
    return mean, sqrt((tot2 / n - mean * mean) / n)


def lot_flow(N, p, n_s, POD_s, s, adj, w_kg):
    """A lot is sampled (n_s items, accept if none defective); a rejected lot is screened 100 % with
    detection probability POD_s per defect.  Returns expected quantities per lot of N with D = N p defects."""
    D = round(N * p)
    p_acc = hyper_p_none(N, D, n_s)
    p_rej = 1.0 - p_acc
    found = D * POD_s
    att = found * repair_attempts(s)
    return {
        "D": D, "p_accept": p_acc, "p_reject": p_rej,
        "exams_per_lot": n_s + p_rej * (N - n_s),
        "residual_defects": p_acc * D + p_rej * D * (1.0 - POD_s),
        "retests": p_rej * att * (1 + adj),
        "metal_kg": p_rej * att * w_kg,
    }


# ------------------------------------------------------------------ turnover dossier
# [start: turn]
def system_expected_missing(n_comp: int, q_types) -> float:
    return n_comp * sum(1.0 - q for q in q_types)


def system_p_component_complete(q_types) -> float:
    r = 1.0
    for q in q_types:
        r *= q
    return r
# [end: turn]


# ------------------------------------------------------------------ v5 additions (2026-12-24)
# [start: atmost]
def seen_or_fewer(k, N, M, n, s=1.0):
    """Chance of k or fewer findings when n of N pieces are drawn at random, M are bad and each bad
    piece that is drawn is recognised with chance s."""
    tot, base = 0.0, comb(N, n)
    for i in range(0, min(M, n) + 1):
        if n - i > N - M:
            continue
        see = 1.0 if i <= k else 0.0 if s >= 1.0 else binom_cdf(k, i, s)
        if see:
            tot += comb(M, i) * comb(N - M, n - i) / base * see
    return tot


def at_most(N, n, k, s=1.0, conf=0.95):
    """Largest number M of bad pieces in the lot that the sample does not contradict.  The chance
    of so few findings falls with M, so the interval is halved."""
    lo, hi = k, N + 1
    while hi - lo > 1:
        M = (lo + hi) // 2
        if seen_or_fewer(k, N, M, n, s) < 1.0 - conf:
            hi = M
        else:
            lo = M
    return lo
# [end: atmost]


def at_most_left(N, n, k, s=1.0, conf=0.95):
    """The same after the k pieces found have been put right."""
    return at_most(N, n, k, s, conf) - k


def plan_errors(NE, nE, NW, nW, x):
    """Largest chance, over all numbers of bad pieces, that a sentence of the evening is false when the x
    further pieces go to the wall whose bound on the rest is larger (a tie: the first wall).
    Returns ((either, ME, MW), (first wall, ME, MW))."""
    import numpy as np

    def wall(N, n):
        now = [at_most(N, n, k) for k in range(n + 1)]
        later = [at_most(N, n + x, k) for k in range(n + x + 1)]
        p, w0, w1 = (np.zeros((N + 1, n + 1)) for _ in range(3))
        for M in range(N + 1):
            for k in range(max(0, n - (N - M)), min(M, n) + 1):
                p[M, k] = comb(M, k) * comb(N - M, n - k) / comb(N, n)
                w0[M, k] = now[k] < M
                R, B = N - n, M - k                          # pieces and bad pieces not yet measured
                w1[M, k] = sum(comb(B, j) * comb(R - B, x - j) for j in range(0, min(B, x) + 1)
                               if x - j <= R - B and later[k + j] < M) / comb(R, x)
        return np.array([u - k for k, u in enumerate(now)]), p, w0, w1

    lE, pE, e0, e1 = wall(NE, nE)
    lW, pW, w0, w1 = wall(NW, nW)
    first = (lE[:, None] >= lW[None, :]).astype(float)       # finds in the two walls -> which wall gets x
    right = lambda a, b, t: np.einsum("mk,kl,nl->mn", pE * a, t, pW * b)
    either = 1.0 - right(1 - e1, 1 - w0, first) - right(1 - e0, 1 - w1, 1 - first)
    east = right(e1, np.ones_like(w0), first) + right(e0, np.ones_like(w0), 1 - first)
    out = []
    for t in (either, east):
        i, j = np.unravel_index(t.argmax(), t.shape)
        out.append((float(t[i, j]), int(i), int(j)))
    return out


def grids_bound(G, g):
    """Largest number of wholly bad grids of G that g whole grids, drawn at random and all good, leave open."""
    return at_most(G, g, 0)


def two_methods_common(f, rho, s, a50, a50_2, s2, sx, ac):
    """Flaws above ac left by two methods, per flaw.  The share rho of the variance of each log signal
    belongs to the flaw, and the share f of that part is common to the two methods, so the two log
    signals of one flaw have the correlation f rho."""
    import numpy as np
    from scipy.special import ndtr
    x = np.linspace(log(ac), log(ac) + 9.0 * sx, 401)
    w = np.ones(401)
    w[1:-1:2], w[2:-1:2] = 4.0, 2.0
    w = w * (x[1] - x[0]) / 3.0 * np.exp(-0.5 * (x / sx) ** 2) / (sx * sqrt(2.0 * math.pi))
    c = f * rho
    u = np.linspace(-8.0, 8.0, 321)                          # the common part, in standard deviations
    v = np.exp(-0.5 * u ** 2)
    v = v / v.sum()
    m1 = ndtr((-(x[:, None] - log(a50)) / s - sqrt(c) * u) / sqrt(1.0 - c))
    m2 = ndtr((-(x[:, None] - log(a50_2)) / s2 - sqrt(c) * u) / sqrt(1.0 - c))
    return float(w @ ((m1 * m2) @ v))


def two_looks(s, share):
    """Chance that a bad piece is recognised in at least one of two looks; `share` of the misses of the
    first look would be missed by the second look whatever happens."""
    return 1.0 - (1.0 - s) * (share + (1.0 - share) * (1.0 - s))


def expected_left(N, n, k, mean, rho):
    """Mean number of bad pieces among the N - n not measured, when the chance per piece differs from wall
    to wall as a beta distribution (mean, intra-wall correlation rho) and k of n were found bad."""
    a, b = beta_params(mean, rho)
    return (N - n) * (a + k) / (a + b + n)


def crossing(m1, s1, m2, s2):
    """Strength at which two normal distributions have the same share below."""
    return (m1 * s2 - m2 * s1) / (s2 - s1)


def rate_limit_above_truth(k, n, p=0.05):
    """Chance that  mean - k s  of n results lies above the true p-value of the population."""
    from scipy.stats import nct
    z = zq(1.0 - p)
    return 1.0 - float(nct.cdf(k * sqrt(n), n - 1, z * sqrt(n)))


def large_left(rho, s, a50, a50_2, s2, sx, ac, mu=0.0):
    """Per flaw: large flaws (> ac) that stay after one look; two looks if independent; the same method
    twice (share rho of the spread of the signal belongs to the flaw); another method after the first."""
    import numpy as np
    from scipy.special import ndtr
    lo, hi = log(ac), max(log(ac), mu) + 9.0 * sx
    x = np.linspace(lo, hi, 801)
    w = np.ones(801)
    w[1:-1:2], w[2:-1:2] = 4.0, 2.0                       # Simpson weights
    w = w * (hi - lo) / 800 / 3.0 * np.exp(-0.5 * ((x - mu) / sx) ** 2) / (sx * sqrt(2.0 * math.pi))
    miss = ndtr(-(x - log(a50)) / s)
    one, ind = float(w @ miss), float(w @ miss ** 2)
    oth = float(w @ (miss * ndtr(-(x - log(a50_2)) / s2)))
    if rho <= 0.0:
        rep = ind
    elif rho >= 1.0:
        rep = one
    else:
        sh, se = s * sqrt(rho), s * sqrt(1.0 - rho)
        h = np.linspace(-8.0 * sh, 8.0 * sh, 321)
        v = np.exp(-0.5 * (h / sh) ** 2)
        v = v / v.sum()
        rep = float(w @ (ndtr(-(x[:, None] + h[None, :] - log(a50)) / se) ** 2 @ v))
    return one, ind, rep, oth
