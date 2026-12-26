r"""Chapter 73 model: pure functions for the arithmetic of evidence on access.

Nothing here reads a file and nothing here measures a patient. Every function turns design inputs
(register group acc73, or another chapter's key read by name in common.py) into a design quantity,
a precision, a bound or a sensitivity. Raw strings only; no backslash command is built by hand.
"""
from __future__ import annotations

import math
from statistics import NormalDist

import numpy as np

ND = NormalDist()


def Phi(z):
    return ND.cdf(z)


def Phiinv(p):
    return ND.inv_cdf(p)


# ---------------------------------------------------------------- supply availability and spells
def diverse_unavailability(a1, a2, beta):
    """Two unlike sources, Chapter 5's form: independent parts (1-beta)u_i and a shared event
    beta*min(u1,u2) (rare-event sum). Returns the unavailability of the pair."""
    u1, u2 = 1.0 - a1, 1.0 - a2
    return (1.0 - beta) * u1 * (1.0 - beta) * u2 + beta * min(u1, u2)


def days_without(a, days):
    """Expected days per year without supply at daily availability a."""
    return (1.0 - a) * days


def spells_daily(a, days):
    """Independent days: a spell starts on a down day that follows an up day, so the expected
    number of spells per year is days*a*(1-a); the mean spell length is 1/a days (geometric)."""
    return days * a * (1.0 - a), 1.0 / a


def spells_renewal(mtbf, mttr, days):
    """Up and down periods alternate (renewal view): cycles per year days/(mtbf+mttr), mean spell mttr."""
    return days / (mtbf + mttr), mttr


def availability_from_mtbf(mtbf, mttr):
    return mtbf / (mtbf + mttr)


def simulate_longest_spell(rng, a, days, years, model, mttr=None):
    """Longest run of down days in each simulated year. model 'daily': independent down days with
    probability 1-a. model 'renewal': exponential up and down periods with mean mtbf and mttr chosen
    so that availability is a (mttr given)."""
    out = np.zeros(years)
    nd = np.zeros(years)
    if model == "daily":
        down = rng.random((years, days)) > a
        for y in range(years):
            run = best = 0
            for v in down[y]:
                run = run + 1 if v else 0
                best = max(best, run)
            out[y] = best
            nd[y] = down[y].sum()
        return out, nd
    mtbf = mttr * a / (1.0 - a)
    for y in range(years):
        t, up, best, tot = 0.0, True, 0.0, 0.0
        while t < days:
            d = rng.exponential(mtbf if up else mttr)
            d = min(d, days - t)
            if not up:
                best = max(best, d)
                tot += d
            t += d
            up = not up
        out[y] = best
        nd[y] = tot
    return out, nd


# ---------------------------------------------------------------- decay window and reach
def decay_factor(t_total_min, half_life_min):
    """F = 2**(t/T): activity at the end-of-bombardment over activity at the time asked about."""
    return 2.0 ** (t_total_min / half_life_min)


def max_transit_min(half_life_min, f_max, t_process_min, t_wait_min):
    return half_life_min * math.log2(f_max) - t_process_min - t_wait_min


def reach_km(t_transit_min, speed_kmh):
    return max(0.0, t_transit_min) / 60.0 * speed_kmh


# ---------------------------------------------------------------- precision of indicators
def binom_se(p, n):
    return math.sqrt(p * (1.0 - p) / n)


def design_effect(m_cluster, icc):
    """Variance inflation of a clustered sample: 1 + (m-1) icc."""
    return 1.0 + (m_cluster - 1.0) * icc


# ---------------------------------------------------------------- missing data: Manski bounds
def worst_bounds(p_obs, miss):
    """The indicator is a proportion p_obs among the (1-miss) of records that could be linked; the
    unlinked share miss may have any outcome. The whole-population proportion lies in
    [p_obs(1-miss), p_obs(1-miss)+miss]."""
    return p_obs * (1.0 - miss), p_obs * (1.0 - miss) + miss


# ---------------------------------------------------------------- small cells
def poisson_cdf(k, mean):
    s, term = 0.0, math.exp(-mean)
    for i in range(0, k + 1):
        s += term
        term *= mean / (i + 1)
    return s


def share_suppressed(mean_monthly, k):
    """Chance that a district-month with Poisson mean `mean_monthly` has a count BELOW the
    reporting threshold k (a cell is suppressed when 0 < n < k; n = 0 is not suppressed)."""
    p_lt_k = poisson_cdf(k - 1, mean_monthly)
    p0 = math.exp(-mean_monthly)
    return p_lt_k - p0


# ---------------------------------------------------------------- interrupted time series
def its_design(n, t0):
    t = np.arange(n, dtype=float)
    post = (t >= t0).astype(float)
    return np.column_stack([np.ones(n), t, post, post * (t - t0)])


def its_fit(y, t0, lag=3):
    """OLS segmented regression y = b0 + b1 t + b2 post + b3 post (t-t0), with the classical
    standard errors and Newey-West (Bartlett kernel, `lag`) standard errors."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    X = its_design(n, t0)
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    s2 = float(e @ e) / (n - X.shape[1])
    se_ols = np.sqrt(np.diag(s2 * XtX_inv))
    S = (X * e[:, None]).T @ (X * e[:, None])
    for L in range(1, lag + 1):
        w = 1.0 - L / (lag + 1.0)
        G = (X[L:] * e[L:, None]).T @ (X[:-L] * e[:-L, None])
        S += w * (G + G.T)
    V = XtX_inv @ S @ XtX_inv * n / (n - X.shape[1])
    se_nw = np.sqrt(np.diag(V))
    rho = float(e[1:] @ e[:-1] / (e @ e))
    return {"b": b, "se_ols": se_ols, "se_nw": se_nw, "resid_rho": rho, "s": math.sqrt(s2), "e": e}


def ar1_noise(rng, n, rho, sd):
    e = np.zeros(n)
    e[0] = rng.normal(0.0, sd)
    s_in = sd * math.sqrt(1.0 - rho * rho)
    for i in range(1, n):
        e[i] = rho * e[i - 1] + rng.normal(0.0, s_in)
    return e


def did(pre_t, post_t, pre_c, post_c):
    """Difference in differences of group means."""
    return (post_t - pre_t) - (post_c - pre_c)


def weighted_gini(values, weights):
    """Gini coefficient of `values` over a population with `weights` (exact pairwise form)."""
    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    mu = float((v * w).sum())
    num = 0.0
    for i in range(len(v)):
        for j in range(len(v)):
            num += w[i] * w[j] * abs(v[i] - v[j])
    return num / (2.0 * mu)


# ---------------------------------------------------------------- a mean of two groups
def mix(p, w):
    """share of the whole when the second group is a fraction w of the people counted"""
    return (1.0 - w) * p[0] + w * p[1]


def mix_split(p0, p1, w0, w1):
    """exact split of the change: groups with the new mix, and the mix with the old shares"""
    imp = (1.0 - w1) * (p1[0] - p0[0]) + w1 * (p1[1] - p0[1])
    return imp, -(w1 - w0) * (p0[0] - p0[1])


def mix_split_old(p0, p1, w0, w1):
    """the other exact split: groups with the old mix, and the mix with the new shares"""
    imp = (1.0 - w0) * (p1[0] - p0[0]) + w0 * (p1[1] - p0[1])
    return imp, -(w1 - w0) * (p1[0] - p1[1])


def mix_threshold(p1, S0):
    """fraction of the second (lower) group above which the whole falls below S0; needs p1[0] > p1[1]"""
    return (p1[0] - S0) / (p1[0] - p1[1])


# ---------------------------------------------------------------- number of records
def n_per_period(p1, p2, conf=0.95, power=0.80):
    """records in each of two periods so that a two-sided test sees p1 -> p2 with the given power"""
    za, zb = Phiinv(0.5 + conf / 2.0), Phiinv(power)
    pb = 0.5 * (p1 + p2)
    a = za * math.sqrt(2 * pb * (1 - pb)) + zb * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))
    return (a / (p1 - p2)) ** 2


def binom_pmf(n, p):
    k = np.arange(n + 1)
    lg = np.array([math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) for i in range(n + 1)])
    return np.exp(lg + k * math.log(p) + (n - k) * math.log(1 - p))


def p_diff_at_least(n, p, d):
    """probability that two samples of n with the SAME rate p differ by d or more counts, either way"""
    f = binom_pmf(n, p)
    g = np.convolve(f, f[::-1])          # distribution of X - Y, index n is zero
    return float(g[: n - d + 1].sum() + g[n + d:].sum())


def se_diff(p0, n0, p1, n1):
    """standard error of the difference of two independent shares"""
    return math.sqrt(p0 * (1 - p0) / n0 + p1 * (1 - p1) / n1)


def mixed_day_effect(p, whole, size):
    """design effect when a share `whole` of all slots is lost as complete days of `size` slots and the
    rest of the loss (total p) falls independently on the other slots"""
    q = (p - whole) / (1.0 - whole)
    rho = (whole + (1.0 - whole) * q * q - p * p) / (p * (1.0 - p))
    return design_effect(size, rho)


def any_false_alarm(k, alpha=0.05):
    """chance that at least one of k independent indicators passes a test at alpha although nothing changed"""
    return 1.0 - (1.0 - alpha) ** k
