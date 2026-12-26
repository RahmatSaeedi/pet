r"""Chapter 62 model: pure functions for procurement, contracts and vendor integration.

Nothing here reads a file and nothing here is a contract term, a limit or a procedure.  Every
function is arithmetic on numbers the caller passes in; the lesson programs take their inputs from
the register group procure62 (tag c, A-1220 ... A-1235).  Raw strings only."""
from __future__ import annotations

import math

SQRT2 = math.sqrt(2.0)
SQRT2PI = math.sqrt(2.0 * math.pi)


# --------------------------------------------------------------------------- critical path method
def cpm(tasks):
    """tasks: list of (name, duration, [predecessor names]) in any order.

    Returns a dict name -> dict(d, ES, EF, LS, LF, TF, FF) and the project length."""
    d = {t[0]: float(t[1]) for t in tasks}
    pred = {t[0]: list(t[2]) for t in tasks}
    succ = {n: [] for n in d}
    for n, ps in pred.items():
        for p in ps:
            succ[p].append(n)
    order, seen = [], set()

    def visit(n):
        if n in seen:
            return
        seen.add(n)
        for p in pred[n]:
            visit(p)
        order.append(n)

    for n in d:
        visit(n)
    es, ef = {}, {}
    for n in order:
        es[n] = max((ef[p] for p in pred[n]), default=0.0)
        ef[n] = es[n] + d[n]
    length = max(ef.values())
    lf, ls = {}, {}
    for n in reversed(order):
        lf[n] = min((ls[s] for s in succ[n]), default=length)
        ls[n] = lf[n] - d[n]
    out = {}
    for n in order:
        ff = min((es[s] for s in succ[n]), default=length) - ef[n]
        out[n] = dict(d=d[n], ES=es[n], EF=ef[n], LS=ls[n], LF=lf[n], TF=ls[n] - es[n], FF=ff)
    return out, length, order


def critical_names(res, tol=1e-9):
    return [n for n, v in res.items() if abs(v["TF"]) < tol]


def project_delay(res, name, delta):
    """Days the whole project slips when `name` runs `delta` days long: max(0, delta - TF)."""
    return max(0.0, delta - res[name]["TF"])


def project_length_with(tasks, name, delta):
    t2 = [(n, (d + delta if n == name else d), p) for n, d, p in tasks]
    return cpm(t2)[1]


# --------------------------------------------------------------------------- normal and lognormal
def phi(z):
    return math.exp(-0.5 * z * z) / SQRT2PI


def Phi(z):
    return 0.5 * (1.0 + math.erf(z / SQRT2))


def lognorm_cdf(t, median, s):
    if t <= 0.0:
        return 0.0
    return Phi((math.log(t) - math.log(median)) / s)


def p_all_independent(items, T):
    """items: [(name, median, s)].  P(every lead time <= T) for independent items."""
    p = 1.0
    for _, m, s in items:
        p *= lognorm_cdf(T, m, s)
    return p


def p_all_common(items, T, q, D):
    """One shared shock with probability q adds D days to EVERY item; given the shock status the
    items are independent.  Exact mixture."""
    base = p_all_independent(items, T)
    shocked = p_all_independent(items, T - D)
    return (1.0 - q) * base + q * shocked


def marginal_cdf(item, T, q, D):
    _, m, s = item
    return (1.0 - q) * lognorm_cdf(T, m, s) + q * lognorm_cdf(T - D, m, s)


def p_all_product_of_marginals(items, T, q, D):
    p = 1.0
    for it in items:
        p *= marginal_cdf(it, T, q, D)
    return p


def frechet_bounds(ps):
    """Bounds on P(all events) given only the marginals, whatever the dependence."""
    return max(0.0, sum(ps) - (len(ps) - 1)), min(ps)


def poisson_binomial(ps):
    """pmf of the number of successes among independent trials with probabilities ps."""
    pmf = [1.0]
    for p in ps:
        new = [0.0] * (len(pmf) + 1)
        for k, v in enumerate(pmf):
            new[k] += v * (1.0 - p)
            new[k + 1] += v * p
        pmf = new
    return pmf


def late_count_pmf_common(items, T, q, D):
    """pmf of the number of items LATE (lead time > T) under the shared-shock mixture."""
    pl0 = [1.0 - lognorm_cdf(T, m, s) for _, m, s in items]
    pl1 = [1.0 - lognorm_cdf(T - D, m, s) for _, m, s in items]
    a, b = poisson_binomial(pl0), poisson_binomial(pl1)
    return [(1.0 - q) * x + q * y for x, y in zip(a, b)]


def late_count_pmf_indep(items, T, q, D):
    pls = [1.0 - marginal_cdf(it, T, q, D) for it in items]
    return poisson_binomial(pls)


# --------------------------------------------------------------------------- loss function, data
def expected_lateness(promised, needed, sd):
    """E[max(0, X - needed)] for X ~ Normal(promised, sd^2): sd (phi(z) - z (1 - Phi(z)))."""
    z = (needed - promised) / sd
    return sd * (phi(z) - z * (1.0 - Phi(z)))


def p_late(promised, needed, sd):
    return 1.0 - Phi((needed - promised) / sd)


# --------------------------------------------------------------------------- contract risk sharing
def effort(u, k):
    """Optimal cost-saving effort of a contractor who bears the share u of the cost."""
    return u / k


def owner_cost(u, C0, sigma, k, rho):
    """Owner's expected payment when the contractor's certainty equivalent is zero."""
    a = effort(u, k)
    return (C0 - a) + 0.5 * k * a * a + 0.5 * rho * (u * sigma) ** 2


def best_share(k, rho, sigma):
    return 1.0 / (1.0 + k * rho * sigma * sigma)


def contractor_sd(u, sigma):
    return u * sigma


def best_share_both(k, rho, rho_owner, sigma):
    """Best share when the owner dislikes spread too: u = (1 + k rho_o s^2)/(1 + k (rho + rho_o) s^2)."""
    return (1.0 + k * rho_owner * sigma ** 2) / (1.0 + k * (rho + rho_owner) * sigma ** 2)


def owner_sd(u, sigma):
    return (1.0 - u) * sigma


# --------------------------------------------------------------------------- responsibility matrix
def gaps_overlaps(matrix):
    rows = [sum(r) for r in matrix]
    return [i for i, s in enumerate(rows) if s == 0], [i for i, s in enumerate(rows) if s > 1], rows


def expected_undetected(rows, p_err, d):
    return sum(p_err * (1.0 - d) ** k for k in rows)


# --------------------------------------------------------------------------- long-lead decision
def early_gain_days(wait, flt):
    """Project days saved by ordering `wait` days earlier, for an item whose float is flt when it is
    ordered at day 0: ordered `wait` days later it is late by (wait - flt)+, and ordering early can
    recover at most `wait` days."""
    return min(wait, max(0.0, wait - flt))


def early_cost(q, R, price, carry, wait):
    return q * R + price * carry * wait / 365.0


# --------------------------------------------------------------------------- bid scoring
def score_price_ratio(prices):
    pm = min(prices)
    return [100.0 * pm / p for p in prices]


def score_price_minmax(prices):
    lo, hi = min(prices), max(prices)
    return [100.0 * (hi - p) / (hi - lo) for p in prices]


def score_price_ref(prices, ref, span=0.5):
    """Linear around a reference price: 100 at ref, 0 at ref(1+span), clipped to [0, 200]."""
    return [max(0.0, min(200.0, 100.0 * (1.0 - (p - ref) / (span * ref)))) for p in prices]


def score_min_better(values):
    """Lower is better (delivery days): ratio of the best to the value."""
    b = min(values)
    return [100.0 * b / v for v in values]


def weighted(scores_by_criterion, w):
    n = len(scores_by_criterion[0])
    return [sum(w[j] * scores_by_criterion[j][i] for j in range(len(w))) for i in range(n)]


def reweight(w, j, wj):
    """Move weight j to wj and scale the others so that the sum stays one."""
    f = (1.0 - wj) / (1.0 - w[j])
    return [wj if i == j else x * f for i, x in enumerate(w)]


def crossing_weight(vi, vj, w, j):
    """Weight of criterion j at which bids i and j tie, others scaled; None when parallel.
    vi, vj: lists of criterion scores of two bids.  V(w) is linear in w."""
    base = 1.0 - w[j]
    ai = sum(w[k] * vi[k] for k in range(len(w)) if k != j) / base
    aj = sum(w[k] * vj[k] for k in range(len(w)) if k != j) / base
    # V_i(x) = x vi[j] + (1-x) ai
    den = (vi[j] - ai) - (vj[j] - aj)
    if abs(den) < 1e-15:
        return None
    return (aj - ai) / den


# --------------------------------------------------------------------------- present value and TCO
def pv_single(x, r, t):
    return x / (1.0 + r) ** t


def annuity_factor(r, n):
    """Present value of one unit paid at the end of each of n years."""
    if abs(r) < 1e-12:
        return float(n)
    return (1.0 - (1.0 + r) ** (-n)) / r


def tco(price, milestones, annual, life, r, start=0.0):
    """price paid on milestones [(year after the contract, share)], plus `annual` at the end of each year of
    life; the years of life begin `start` years after the contract (the opening).  Present value on the day of
    the contract; money of one year, so r is a REAL rate."""
    pay = sum(price * s / (1.0 + r) ** t for t, s in milestones)
    return pay + annual * annuity_factor(r, life) / (1.0 + r) ** start


def crf(r, n):
    """Capital recovery factor: the level annual payment with present value one."""
    if abs(r) < 1e-12:
        return 1.0 / n
    return r / (1.0 - (1.0 + r) ** (-n))


def solve_bisect(f, lo, hi, tol=1e-12, it=200):
    flo, fhi = f(lo), f(hi)
    if flo == 0.0:
        return lo
    if flo * fhi > 0.0:
        return None
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if flo * fm <= 0.0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- make or buy
def total_make(Q, F, v):
    return F + v * Q


def breakeven_Q(F_make, v_make, F_buy, v_buy, extra_cost=0.0):
    """Quantity above which making is cheaper; extra_cost is the schedule penalty of making."""
    return (F_make + extra_cost - F_buy) / (v_buy - v_make)


def p_make_cheaper(Qstar, median, s):
    return 1.0 - lognorm_cdf(Qstar, median, s)


def expected_lognormal(median, s):
    return median * math.exp(0.5 * s * s)


# --------------------------------------------------------------------------- supplier qualification
def posterior_bad_given_pass(pi, s, f):
    num = pi * (1.0 - s)
    return num / (num + (1.0 - pi) * (1.0 - f))


def p_pass(pi, s, f):
    return pi * (1.0 - s) + (1.0 - pi) * (1.0 - f)


def pass_unfit(pi, seen, s, f, audits):
    """Share of all makers that pass `audits` audits: (unfit, fit).  A part 1 - seen of the unfit has a fault the
    audit never looks at; the others are rejected with s each time, independently."""
    return pi * ((1.0 - seen) + seen * (1.0 - s) ** audits), (1.0 - pi) * (1.0 - f) ** audits


def audit_breakeven_cost(pi, s, f, F, G):
    """Largest audit cost for which audit-then-accept costs no more than accepting blindly."""
    return pi * s * F - (pi * s + (1.0 - pi) * f) * G


def expected_cost_audit(pi, s, f, F, G, ca):
    pp = p_pass(pi, s, f)
    return ca + pi * (1.0 - s) * F + (1.0 - pp) * G


# --------------------------------------------------------------------------- acceptance sampling
def binom_pmf(k, n, p):
    return math.comb(n, k) * p ** k * (1.0 - p) ** (n - k)


def binom_cdf(c, n, p):
    return sum(binom_pmf(k, n, p) for k in range(c + 1))


def accept_prob(n, c, p):
    """Binomial operating-characteristic: P(at most c defectives in a sample of n)."""
    return binom_cdf(c, n, p)


def hyper_pmf(k, N, D, n):
    return math.comb(D, k) * math.comb(N - D, n - k) / math.comb(N, n)


def accept_prob_lot(N, D, n, c):
    """Exact accept probability for a finite lot of N with D defectives."""
    return sum(hyper_pmf(k, N, D, n) for k in range(min(c, D, n) + 1))


def find_plan(p1, alpha, p2, beta, n_max=2000, c_max=60):
    """Smallest n (then c) with Pa(p1) >= 1-alpha and Pa(p2) <= beta, over c = 0, 1, 2, ..."""
    best = None
    for c in range(c_max + 1):
        for n in range(max(c, 1), n_max + 1):
            if accept_prob(n, c, p2) <= beta:
                if accept_prob(n, c, p1) >= 1.0 - alpha:
                    if best is None or n < best[0]:
                        best = (n, c)
                    break
                # the p2 condition is met but p1 is not: larger n only lowers Pa(p1), so stop
                break
    return best


def upper_bound(n, c, alpha, tol=1e-13):
    """Largest p with P(X <= c; n, p) >= alpha: the one-sided upper confidence bound after c
    defectives in n.  For c = 0 it is 1 - alpha^(1/n)."""
    return solve_bisect(lambda p: binom_cdf(c, n, p) - alpha, 0.0, 1.0 - 1e-12, tol=tol)


def aoq(n, c, p, N):
    """Average outgoing quality when rejected lots are fully inspected and corrected."""
    pa = accept_prob(n, c, p)
    return p * pa * (N - n) / N


def betabinom_pmf(k, n, a, b):
    lg = math.lgamma
    return math.exp(math.log(math.comb(n, k)) + lg(a + k) + lg(b + n - k) - lg(a + b + n)
                    + lg(a + b) - lg(a) - lg(b))


def betabinom_cdf(c, n, a, b):
    return sum(betabinom_pmf(k, n, a, b) for k in range(c + 1))


def beta_params(p, icc):
    """Beta(a, b) with mean p and intra-lot correlation icc = 1/(a+b+1)."""
    s = 1.0 / icc - 1.0
    return p * s, (1.0 - p) * s


def max_defectives_zero_found(N, n, alpha):
    """Largest D in a lot of N for which seeing zero defectives in n still has probability >= alpha."""
    best = 0
    for D in range(0, N - n + 1):
        if hyper_pmf(0, N, D, n) >= alpha:
            best = D
        else:
            break
    return best


# --------------------------------------------------------------------------- interfaces
def pairs(N):
    return N * (N - 1) // 2


def p_any_defect(M, p):
    return 1.0 - (1.0 - p) ** M


def group_interfaces(N, G):
    """Inside each of G equal groups all pairs; between groups, one lead-to-lead pair each."""
    g = N / G
    return G * g * (g - 1.0) / 2.0 + G * (G - 1.0) / 2.0


def best_groups_continuous(N):
    return (N * N / 2.0) ** (1.0 / 3.0)


def degrees(nodes, edges):
    deg = {n: 0 for n in nodes}
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    return deg


# --------------------------------------------------------------------------- spares
def pois_pmf(k, mu):
    return math.exp(-mu + k * math.log(mu) - math.lgamma(k + 1)) if mu > 0 else (1.0 if k == 0 else 0.0)


def pois_cdf(s, mu):
    return sum(pois_pmf(k, mu) for k in range(s + 1))


def min_spares(mu, target, s_max=200):
    for s in range(s_max + 1):
        if pois_cdf(s, mu) >= target:
            return s
    return None


def compound_pmf(mu1, mu_b, m, kmax=60):
    """pmf of total units failed when single failures arrive Poisson(mu1) and batch events
    arrive Poisson(mu_b), each batch failing m units."""
    single = [pois_pmf(k, mu1) for k in range(kmax + 1)]
    batch = [0.0] * (kmax + 1)
    for j in range(0, kmax // m + 1):
        batch[j * m] += pois_pmf(j, mu_b)
    out = [0.0] * (kmax + 1)
    for i, a in enumerate(single):
        if a < 1e-18:
            continue
        for j, b in enumerate(batch):
            if i + j > kmax:
                break
            out[i + j] += a * b
    return out


def min_spares_pmf(pmf, target):
    acc = 0.0
    for s, v in enumerate(pmf):
        acc += v
        if acc >= target:
            return s
    return None
