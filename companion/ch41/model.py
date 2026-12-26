"""Chapter 41 model: the small closed forms of a design-process chapter.

Every function is pure (no file reading) so the tests can check it by hand.
The numbers that drive them are teaching values (register group ch41, tag c) or
values other chapters publish and the programs read by key name. None is a
regulatory criterion, a limit, a setpoint or a statement about adequacy."""
from __future__ import annotations

import math
import random


# ---- phases: commitment against knowledge (lesson c-phases) --------------
def phase_rework(closed, know, fan):
    """Per phase p: closed_p (1 - know_p) fan_p, the expected rework items per decision
    when a decision closed in phase p is later found wrong. Returns (list, total)."""
    parts = [c * (1.0 - k) * f for c, k, f in zip(closed, know, fan)]
    return parts, sum(parts)


def wrong_share(closed, know):
    return sum(c * (1.0 - k) for c, k in zip(closed, know))


# ---- inputs: sensitivity and variance budget (lesson c-inputs) ----------
def drain_time_s(area, cd, dia, depth, h_top, g=9.80665):
    """Torricelli drain of a tank of free area A through an opening of diameter d at the
    floor from depth H down to height h_top: t = A/(Cd a) sqrt(2/g) (sqrt H - sqrt h)."""
    a = math.pi * dia ** 2 / 4.0
    return area / (cd * a) * math.sqrt(2.0 / g) * (math.sqrt(depth) - math.sqrt(h_top))


def log_sens(f, x, i, h=1e-5):
    """d ln f / d ln x_i by a central difference on ln x_i."""
    up = list(x)
    dn = list(x)
    up[i] *= math.exp(h)
    dn[i] *= math.exp(-h)
    return (math.log(f(*up)) - math.log(f(*dn))) / (2 * h)


def variance_budget(sens, sig):
    """Relative variance contributions (S_i sigma_i)^2 and their sum."""
    c = [(s * g) ** 2 for s, g in zip(sens, sig)]
    return c, sum(c)


# ---- design basis: frequency bins (lesson c-basis) ----------------------
def freq_class(f, aoo_min, dba_min):
    if f >= aoo_min:
        return "AOO"
    if f >= dba_min:
        return "DBA"
    return "BDBA"


def loglog_slope(x1, y1, x2, y2):
    return math.log(y2 / y1) / math.log(x2 / x1)


# ---- classification: a decision function (lesson d-class) ---------------
def risk_index(f, d, share=1.0):
    """E = F D share, Gy per year (a consequence-weighted challenge rate)."""
    return f * d * share


def classify(e, thresholds=(1e-6, 1e-8, 1e-10), names=("SC-1", "SC-2", "SC-3", "NC")):
    for t, n in zip(thresholds, names):
        if e >= t:
            return n
    return names[-1]


def decades_to_threshold(e, thresholds=(1e-6, 1e-8, 1e-10)):
    """log10(E / nearest threshold): positive above it, negative below."""
    if e <= 0:
        return float("-inf")
    best = min(thresholds, key=lambda t: abs(math.log10(e / t)))
    return math.log10(e / best)


# ---- seismic: hazard times fragility (lesson d-seismic) -----------------
def hazard(a, h0, a0, p):
    return h0 * (a / a0) ** (-p)


def level_for(h, h0, a0, p):
    return a0 * (h0 / h) ** (1.0 / p)


def pf_closed(am, beta, h0, a0, p):
    """P_F = H(A_m) exp(p^2 beta^2 / 2) for a power-law hazard and a lognormal capacity."""
    return hazard(am, h0, a0, p) * math.exp(0.5 * p * p * beta * beta)


def pf_numeric(am, beta, h0, a0, p, n=20001, span=8.0):
    """E[H(A)] by the trapezoid rule in u = ln(a/A_m) over +-span*beta (independent of the
    closed form: it never uses the moment formula of the lognormal)."""
    lo, hi = -span * beta, span * beta
    du = (hi - lo) / (n - 1)
    s = 0.0
    for i in range(n):
        u = lo + i * du
        w = math.exp(-0.5 * (u / beta) ** 2) / (beta * math.sqrt(2 * math.pi))
        s += w * hazard(am * math.exp(u), h0, a0, p) * (0.5 if i in (0, n - 1) else 1.0)
    return s * du


def capacity_for(target, beta, h0, a0, p):
    """Median capacity that gives P_F = target."""
    h_needed = target / math.exp(0.5 * p * p * beta * beta)
    return level_for(h_needed, h0, a0, p)


# ---- V-model escape (lesson e-vmodel) ------------------------------------
def v_escape(inject, e_diag, e_off, order=None):
    """Defects injected at level i (0 = needs ... 3 = build) meet the right-leg tests from
    the bottom up (level 3, 2, 1, 0). Test j detects a level-i defect with probability
    e_diag[j] if j == i else e_off. Returns (escape share per level, found-at matrix)."""
    n = len(inject)
    order = order or list(range(n - 1, -1, -1))
    esc, found = [], []
    for i in range(n):
        left = 1.0
        row = []
        for j in order:
            e = e_diag[j] if j == i else e_off
            row.append(inject[i] * left * e)
            left *= (1.0 - e)
        esc.append(inject[i] * left)
        found.append(row)
    return esc, found


def mean_cost(found, order, cost):
    tot = sum(sum(r) for r in found)
    c = sum(r[k] * cost[order[k]] for r in found for k in range(len(order)))
    return c / tot if tot else 0.0


# ---- requirements allocation (lesson e-req) -------------------------------
def alloc_equal(a_sys, n):
    return a_sys ** (1.0 / n)


def alloc_weighted(a_sys, w):
    """Split the log availability by weight: A_i = A_sys^(w_i / sum w); the product is A_sys."""
    tot = float(sum(w))
    return [a_sys ** (x / tot) for x in w]


# ---- margin stack (lesson e-margin) ---------------------------------------
Z95 = 1.6448536269514722


def stack_arith(n, sigma, z=Z95):
    """Every factor at its own 95 % value, multiplied: exp(z sigma n)."""
    return math.exp(z * sigma * n)


def stack_rss(n, sigma, z=Z95):
    """Independent log-normal factors: exp(z sigma sqrt n)."""
    return math.exp(z * sigma * math.sqrt(n))


def stack_corr(n, sigma, rho, z=Z95):
    """Equicorrelated log-normal factors: ln P is normal with variance sigma^2 n (1 + (n-1) rho)."""
    return math.exp(z * sigma * math.sqrt(n * (1.0 + (n - 1) * rho)))


def stack_mc(n, sigma, rho, samples, seed, q=0.95, batches=10):
    """Monte Carlo of the same equicorrelated model. Returns (quantile, standard error of the
    quantile estimator from batch means, samples)."""
    rng = random.Random(seed)
    per = samples // batches
    qs = []
    allv = []
    for _ in range(batches):
        vals = []
        for _ in range(per):
            w = rng.gauss(0.0, 1.0)
            s = sum(math.sqrt(rho) * w + math.sqrt(1.0 - rho) * rng.gauss(0.0, 1.0) for _ in range(n))
            vals.append(math.exp(sigma * s))
        vals.sort()
        qs.append(vals[int(q * per)])
        allv.extend(vals)
    allv.sort()
    qa = allv[int(q * len(allv))]
    mean = sum(qs) / batches
    se = math.sqrt(sum((x - mean) ** 2 for x in qs) / (batches - 1) / batches)
    return qa, se, per * batches


# ---- single source of truth (lesson f-bim) --------------------------------
def pairs(k):
    return k * (k - 1) // 2


def p_any_stale(k, p):
    return 1.0 - (1.0 - p) ** k


def p_disagree(k, p):
    """Probability that k copies of one fact do not all agree when each copy is independently
    stale with probability p (a stale copy is wrong in its own way). One copy cannot disagree."""
    return 0.0 if k < 2 else 1.0 - (1.0 - p) ** k


# ---- interfaces: directed graph, strongly connected blocks (lesson f-interfaces)
def scc(n, edges):
    """Kosaraju: the strongly connected components of a directed graph on 0..n-1."""
    adj = [[] for _ in range(n)]
    radj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        radj[b].append(a)
    seen, order = [False] * n, []

    def dfs1(u):
        seen[u] = True
        for v in adj[u]:
            if not seen[v]:
                dfs1(v)
        order.append(u)

    for u in range(n):
        if not seen[u]:
            dfs1(u)
    comp = [-1] * n
    c = 0

    def dfs2(u):
        comp[u] = c
        for v in radj[u]:
            if comp[v] < 0:
                dfs2(v)

    for u in reversed(order):
        if comp[u] < 0:
            dfs2(u)
            c += 1
    groups = {}
    for i, k in enumerate(comp):
        groups.setdefault(k, []).append(i)
    return sorted(groups.values(), key=lambda g: (-len(g), g))


# ---- reviews (lessons f-review, f-capture) --------------------------------
def p_zero(e, lam_s):
    """Poisson: probability a review of expected-defect count lam_s finds nothing."""
    return math.exp(-e * lam_s)


def posterior_cursory(prior_cursory, e_c, e_d, lam_s):
    a = prior_cursory * p_zero(e_c, lam_s)
    b = (1.0 - prior_cursory) * p_zero(e_d, lam_s)
    return a / (a + b)


def lincoln_petersen(n1, n2, m):
    return n1 * n2 / m if m else float("inf")


def chapman(n1, n2, m):
    return (n1 + 1) * (n2 + 1) / (m + 1) - 1.0


def capture_trial(n_true, e1, e2, cv, rng):
    """Two reviewers, independent GIVEN the difficulty of each defect. Detection probability
    of defect i for reviewer r is min(1, e_r d_i) with d_i a unit-mean gamma of coefficient of
    variation cv (cv = 0: every defect equally easy)."""
    n1 = n2 = m = 0
    for _ in range(n_true):
        d = 1.0 if cv == 0 else rng.gammavariate(1.0 / cv ** 2, cv ** 2)
        a = rng.random() < min(1.0, e1 * d)
        b = rng.random() < min(1.0, e2 * d)
        n1 += a
        n2 += b
        m += a and b
    return n1, n2, m


# ---- estimate class (lesson f-estimate) -----------------------------------
def fit_loglog(x, y):
    """Least squares of ln y = a + b ln x; returns (a, b)."""
    lx = [math.log(v) for v in x]
    ly = [math.log(v) for v in y]
    n = len(x)
    mx, my = sum(lx) / n, sum(ly) / n
    b = sum((p - mx) * (q - my) for p, q in zip(lx, ly)) / sum((p - mx) ** 2 for p in lx)
    return my - b * mx, b


def class_of(maturity_pct, lo, hi):
    """Estimate class whose maturity band contains the value (classes listed 5..1);
    where bands overlap the HIGHER class number (the cruder one) is returned first found."""
    for i, (a, b) in enumerate(zip(lo, hi)):
        if a <= maturity_pct <= b:
            return i
    return None
