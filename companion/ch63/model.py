r"""Chapter 63 pure functions (design assurance, configuration management, digital engineering).
Every function is checked by hand in companion/tests/test_ch63_model.py.  Raw strings only.
Only random() is used from the random module, so seeded results do not depend on the Python version."""
from __future__ import annotations

import itertools
import math
import random

# ---------------------------------------------------------------- escape through checks (lesson c-escape)


def escape_indep(p: float, n: int) -> float:
    """n independent checks, each catches with probability p: (1-p)^n."""
    return (1.0 - p) ** n


def escape_mix(p: float, p_blind: float, q: float, n: int) -> float:
    """With probability q a shared condition holds and every check catches with p_blind."""
    return q * (1.0 - p_blind) ** n + (1.0 - q) * (1.0 - p) ** n


def escape_beta(p: float, beta: float, n: int) -> float:
    """Beta-factor form: a fraction beta is invisible to every check (p_blind = 0)."""
    return beta + (1.0 - beta) * (1.0 - p) ** n


def mean_catch(p: float, p_blind: float, q: float) -> float:
    return q * p_blind + (1.0 - q) * p


def catch_cov(p: float, p_blind: float, q: float) -> float:
    """Covariance of two checks' catch events: the variance of the conditional catch probability."""
    return q * (1.0 - q) * (p - p_blind) ** 2


def catch_corr(p: float, p_blind: float, q: float) -> float:
    pb = mean_catch(p, p_blind, q)
    return catch_cov(p, p_blind, q) / (pb * (1.0 - pb))


def n_for_target(target: float, f, n_max: int = 2000):
    for n in range(1, n_max + 1):
        if f(n) <= target:
            return n
    return None


# ---------------------------------------------------------------- two-reviewer estimate (c-capture)


def lincoln(n1: int, n2: int, m: int):
    return None if m == 0 else n1 * n2 / m


def chapman(n1: int, n2: int, m: int) -> float:
    return (n1 + 1.0) * (n2 + 1.0) / (m + 1.0) - 1.0


def remaining(N_hat: float, n1: int, n2: int, m: int) -> float:
    return N_hat - (n1 + n2 - m)


def cv2_delta(n1: float, n2: float, m: float, N: float) -> float:
    """Delta-method squared coefficient of variation of n1*n2/m: (1-n1/N)(1-n2/N)/m."""
    return (1.0 - n1 / N) * (1.0 - n2 / N) / m


def se_delta(n1: int, n2: int, m: int) -> float:
    N = n1 * n2 / m
    return N * math.sqrt(cv2_delta(n1, n2, m, N))


def chapman_moments(N: int, e1: float, e2: float, width: float = 9.0):
    """Exact moments of the Chapman estimate when each of N items is caught by reviewer 1 with e1 and by
    reviewer 2 with e2, independently.  Enumerates n1 ~ Bin(N,e1), then m | n1 ~ Bin(n1,e2) and
    c | n1 ~ Bin(N-n1,e2) (c = caught only by reviewer 2), n2 = m + c, over a window of +-width sd.
    Returns (mean, sd, skewness, excess kurtosis, retained probability)."""
    import numpy as np
    from scipy.stats import binom
    mu1, s1 = N * e1, math.sqrt(N * e1 * (1 - e1))
    lo1, hi1 = max(0, int(mu1 - width * s1)), min(N, int(mu1 + width * s1) + 1)
    w = [0.0, 0.0, 0.0, 0.0, 0.0]
    for n1 in range(lo1, hi1 + 1):
        p1 = binom.pmf(n1, N, e1)
        mu_m, s_m = n1 * e2, math.sqrt(max(n1 * e2 * (1 - e2), 1e-12))
        mu_c, s_c = (N - n1) * e2, math.sqrt(max((N - n1) * e2 * (1 - e2), 1e-12))
        ms = np.arange(max(0, int(mu_m - width * s_m)), min(n1, int(mu_m + width * s_m) + 1) + 1)
        cs = np.arange(max(0, int(mu_c - width * s_c)), min(N - n1, int(mu_c + width * s_c) + 1) + 1)
        pm, pc = binom.pmf(ms, n1, e2), binom.pmf(cs, N - n1, e2)
        M, C = np.meshgrid(ms, cs, indexing="ij")
        est = (n1 + 1.0) * (M + C + 1.0) / (M + 1.0) - 1.0
        P = p1 * np.outer(pm, pc)
        w[0] += P.sum()
        for k in (1, 2, 3, 4):
            w[k] += (P * est ** k).sum()
    tot = w[0]
    mean = w[1] / tot
    ev = [x / tot for x in w]
    var = ev[2] - mean ** 2
    mu3 = ev[3] - 3 * mean * ev[2] + 2 * mean ** 3
    mu4 = ev[4] - 4 * mean * ev[3] + 6 * mean ** 2 * ev[2] - 3 * mean ** 4
    return mean, math.sqrt(var), mu3 / var ** 1.5, mu4 / var ** 2 - 3.0, tot


def sd_se(sd: float, excess_kurtosis: float, n: int) -> float:
    """Standard error of a sample sd from n draws: sd * sqrt((kappa + 2) / (4 n)); kappa = 0 gives the
    normal-theory sd / sqrt(2 (n - 1)) up to the n versus n-1."""
    return sd * math.sqrt((excess_kurtosis + 2.0) / (4.0 * n))


def draw_binomial(rnd: random.Random, n: int, p: float) -> int:
    return sum(1 for _ in range(n) if rnd.random() < p)


# ---------------------------------------------------------------- review closure (c-closure)


def closing_factor(p: float, q: float) -> float:
    """Per-round survival of open defects when a fraction q of the fixes injects a new defect."""
    return 1.0 - p * (1.0 - q)


def burndown(R0: float, p: float, q: float, k: int) -> float:
    return R0 * closing_factor(p, q) ** k


def rounds_to(R0: float, target: float, p: float, q: float) -> int:
    return math.ceil(math.log(target / R0) / math.log(closing_factor(p, q)))


def total_finds(R0: float, q: float) -> float:
    return R0 / (1.0 - q)


def new_share(p: float, q: float) -> float:
    """Share of the pool at the start of the next round that was injected by the fixes."""
    return q * p / (q * p + (1.0 - p))


def q_from_share(p: float, share: float) -> float:
    return share * (1.0 - p) / (p * (1.0 - share))


def fit_loglinear(ys):
    """Least squares of ln y on k = 0..n-1; returns intercept, slope, standard error of slope."""
    n = len(ys)
    xs = list(range(n))
    ly = [math.log(y) for y in ys]
    xb, yb = sum(xs) / n, sum(ly) / n
    sxx = sum((x - xb) ** 2 for x in xs)
    sxy = sum((x - xb) * (y - yb) for x, y in zip(xs, ly))
    b = sxy / sxx
    a = yb - b * xb
    res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ly))
    se = math.sqrt(res / (n - 2) / sxx)
    return a, b, se


def stop_round(R0: float, p: float, q: float, c_round: float, c_escape: float) -> int:
    """First round whose expected finds p R_k times the escape cost no longer exceeds the round cost."""
    k = 0
    while p * burndown(R0, p, q, k) * c_escape > c_round:
        k += 1
    return k


# ---------------------------------------------------------------- verification set cover (d-setcover)


def union_size(sets, chosen) -> int:
    u = set()
    for j in chosen:
        u |= sets[j]
    return len(u)


def greedy_cover(sets, N):
    unc = set(range(1, N + 1))
    chosen = []
    while unc:
        j = max(range(len(sets)), key=lambda j: (len(unc & sets[j]), -j))
        if not unc & sets[j]:
            return None
        chosen.append(j)
        unc -= sets[j]
    return chosen


def exact_cover(sets, N):
    full = set(range(1, N + 1))
    for k in range(1, len(sets) + 1):
        sols = [c for c in itertools.combinations(range(len(sets)), k)
                if set().union(*[sets[i] for i in c]) == full]
        if sols:
            return k, sols
    return None


def cheapest_cover(sets, costs, N):
    full = set(range(1, N + 1))
    best = None
    for k in range(1, len(sets) + 1):
        for c in itertools.combinations(range(len(sets)), k):
            if set().union(*[sets[i] for i in c]) == full:
                cost = sum(costs[i] for i in c)
                if best is None or cost < best[0] - 1e-12:
                    best = (cost, c)
    return best


def fragile(sets, chosen, N):
    """Requirements covered by exactly one chosen activity."""
    return [r for r in range(1, N + 1) if sum(1 for j in chosen if r in sets[j]) == 1]


def random_cover_activities(N: int, s: float) -> float:
    """Expected uncovered after t random activities of size s is N(1-s/N)^t; set to 1."""
    f = s / N
    return math.log(N) / (-math.log(1.0 - f))


def random_cover_exact(N: int, s: int):
    """Exact mean and sd of the number of random activities (each a uniformly chosen set of s DISTINCT
    requirements out of N) until every requirement is covered.  A Markov chain on the covered count k with
    P(k -> k + j) = C(N-k, j) C(k, s-j) / C(N, s); solved in exact Fractions.  Returns (mean, sd) as floats
    plus the exact mean as a Fraction."""
    from fractions import Fraction
    tot = math.comb(N, s)
    P = [[Fraction(math.comb(N - k, j) * math.comb(k, s - j), tot) if 0 <= s - j <= k and j <= N - k else Fraction(0)
          for j in range(0, s + 1)] for k in range(N + 1)]
    E = [Fraction(0)] * (N + 1)
    S = [Fraction(0)] * (N + 1)
    for k in range(N - 1, -1, -1):
        stay = P[k][0]
        E[k] = (1 + sum(P[k][j] * E[k + j] for j in range(1, s + 1) if k + j <= N)) / (1 - stay)
        S[k] = (1 + 2 * sum(P[k][j] * E[k + j] for j in range(0, s + 1) if k + j <= N)
                + sum(P[k][j] * S[k + j] for j in range(1, s + 1) if k + j <= N)) / (1 - stay)
    var = S[0] - E[0] ** 2
    return float(E[0]), math.sqrt(float(var)), E[0]


def min_pairwise_tests(k: int) -> int:
    """Smallest number of binary tests N that cover every pair of values of k two-valued options.
    Katona (1973) and Kleitman and Spencer (1973): N tests can handle at most C(N-1, floor(N/2)-1) options,
    and that bound is attained.  This is the published exact minimum."""
    n = 2
    while math.comb(n - 1, n // 2 - 1) < k:
        n += 1
    return n


# ---------------------------------------------------------------- traceability chain (d-trace)


def gen_links(rows: int, cols: int, mean_links: float, rnd: random.Random):
    p = mean_links / cols
    return [[1 if rnd.random() < p else 0 for _ in range(cols)] for _ in range(rows)]


def bool_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[1 if any(A[i][t] and B[t][j] for t in range(k)) else 0 for j in range(m)] for i in range(n)]


def row_cover(A) -> float:
    return sum(1 for r in A if any(r)) / len(A)


def col_cover(A) -> float:
    return sum(1 for j in range(len(A[0])) if any(A[i][j] for i in range(len(A)))) / len(A[0])


def link_survival(q: float, n: int) -> float:
    return (1.0 - q) ** n


# ---------------------------------------------------------------- document control (e-docs)


def tau_eff(tau: float, T=None) -> float:
    """E[min(D, T)] for an exponential delay D with mean tau: tau (1 - exp(-T/tau))."""
    return tau if T is None else tau * (1.0 - math.exp(-T / tau))


def p_stale(r: float, tau: float, T=None) -> float:
    """Fraction of time one holder's copy is stale: revisions are Poisson(r), each makes the copy stale for
    its own delay D.  M/G/infinity: the number of live windows is Poisson with mean r E[D], so
    P(stale) = 1 - exp(-r E[D]) for ANY delay law; a cap T replaces E[D] by E[min(D, T)]."""
    return 1.0 - math.exp(-r * tau_eff(tau, T))


def mean_max_delay(k: int, tau: float, T=None, steps: int = 200000) -> float:
    """E[max of k independent delays, each exponential(mean tau) capped at T]; uncapped = tau * H_k."""
    if T is None:
        return tau * sum(1.0 / i for i in range(1, k + 1))
    h = T / steps
    tot = 0.0
    for i in range(steps):
        t = (i + 0.5) * h
        tot += 1.0 - (1.0 - math.exp(-t / tau)) ** k
    return tot * h


def p_any_stale(k: int, r: float, tau: float, T=None) -> float:
    """Fraction of time at least one of k holders is stale: the k holders share the revisions, so one
    revision opens a window of length max of the k delays; again M/G/infinity with E[W]."""
    return 1.0 - math.exp(-r * mean_max_delay(k, tau, T))


def p_any_stale_wrong(k: int, r: float, tau: float, T=None) -> float:
    """The tempting wrong answer: treat the k holders as k independent revision streams."""
    return 1.0 - math.exp(-k * r * tau_eff(tau, T))


def p_interrupt(r: float, tau: float, T=None) -> float:
    """P(a further revision arrives before one update finishes), delay exponential(mean tau), capped at T."""
    base = r * tau / (1.0 + r * tau)
    return base if T is None else base * (1.0 - math.exp(-(r + 1.0 / tau) * T))


def rtau_from_p(p: float) -> float:
    return -math.log(1.0 - p)


# ---------------------------------------------------------------- baseline consistency (e-baseline)


def violations(sel: dict, needs: dict):
    bad = []
    for item, r in sel.items():
        for dep, mn in needs.get(item, {}).get(r, {}).items():
            if sel[dep] < mn:
                bad.append((item, r, dep, mn))
    return bad


def count_consistent(items, n_rev, needs):
    tot = ok = 0
    for combo in itertools.product(*[range(1, n + 1) for n in n_rev]):
        tot += 1
        if not violations(dict(zip(items, combo)), needs):
            ok += 1
    return ok, tot


def raise_closure(sel: dict, needs: dict):
    """Raise dependencies until no requirement is violated; returns the steps taken."""
    sel = dict(sel)
    steps = []
    while True:
        bad = violations(sel, needs)
        if not bad:
            return sel, steps
        item, r, dep, mn = bad[0]
        steps.append((dep, sel[dep], mn))
        sel[dep] = mn


def nearest_consistent(items, n_rev, needs, sel):
    best = None
    for combo in itertools.product(*[range(1, n + 1) for n in n_rev]):
        c = dict(zip(items, combo))
        if violations(c, needs):
            continue
        d = sum(1 for i in items if c[i] != sel[i])
        if best is None or d < best[0]:
            best = (d, c)
    return best


# ---------------------------------------------------------------- parallel edits (f-merge)


def p_no_overlap(N: int, n1: int, n2: int) -> float:
    return math.comb(N - n1, n2) / math.comb(N, n2)


def p_no_overlap_exp(N: float, n1: int, n2: int) -> float:
    return math.exp(-n1 * n2 / N)


def zipf_weights(N: int, s: float):
    w = [1.0 / (i ** s) for i in range(1, N + 1)]
    t = sum(w)
    return [x / t for x in w]


def n_eff(weights) -> float:
    return 1.0 / sum(x * x for x in weights)


def p_conflict_branches(T: int, Neff: float, n: int) -> float:
    return 1.0 - math.exp(-math.comb(T, 2) * n * n / Neff)


def sample_files(rnd: random.Random, cum, n: int):
    out = set()
    for _ in range(n):
        u = rnd.random()
        lo, hi = 0, len(cum) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if cum[mid] >= u:
                hi = mid
            else:
                lo = mid + 1
        out.add(lo)
    return out


# ---------------------------------------------------------------- variants (f-variants)


def pair_count(k: int) -> int:
    return 4 * math.comb(k, 2)


def triple_count(k: int) -> int:
    return 8 * math.comb(k, 3)


def covered_t(tests, k: int, t: int) -> int:
    seen = set()
    for T in tests:
        for cols in itertools.combinations(range(k), t):
            seen.add((cols, tuple(T[c] for c in cols)))
    return len(seen)


def pairwise_greedy(k: int, seed: int, cand: int):
    rnd = random.Random(seed)
    need = {(i, j, a, b) for i, j in itertools.combinations(range(k), 2) for a in (0, 1) for b in (0, 1)}
    tests = []
    while need:
        best, bestn = None, -1
        for _ in range(cand):
            order = sorted(range(k), key=lambda _i: rnd.random())
            t = [None] * k
            for c in order:
                gains = []
                for v in (0, 1):
                    g = 0
                    for d in range(k):
                        if t[d] is None or d == c:
                            continue
                        i, j = (c, d) if c < d else (d, c)
                        a, b = (v, t[d]) if c < d else (t[d], v)
                        if (i, j, a, b) in need:
                            g += 1
                    gains.append(g)
                if gains[0] == gains[1]:
                    t[c] = 0 if rnd.random() < 0.5 else 1
                else:
                    t[c] = 0 if gains[0] > gains[1] else 1
            n_new = sum(1 for i, j in itertools.combinations(range(k), 2) if (i, j, t[i], t[j]) in need)
            if n_new > bestn:
                best, bestn = t, n_new
        tests.append(best)
        for i, j in itertools.combinations(range(k), 2):
            need.discard((i, j, best[i], best[j]))
    return tests


def katona_tests(N: int):
    """Kleitman-Spencer construction for an even number of tests N = 2h: one option for every h-subset of
    the N tests that contains test 0 (option is switched ON in exactly those tests).  Returns the tests as
    rows of 0/1 over the C(N-1, h-1) options.  Any two options share test 0 (both ON together) and neither
    set contains the other (so each is ON where the other is OFF); a test outside their union exists
    because |union| <= N - 2 (both OFF together)."""
    h = N // 2
    cols = [set(c_) | {0} for c_ in itertools.combinations(range(1, N), h - 1)]
    return [[1 if i in col else 0 for col in cols] for i in range(N)], len(cols)


def min_tests_bruteforce(k: int) -> int:
    """Smallest t such that some t of the 2^k assignments cover every pair of values of every two options.
    Exhaustive; feasible for k <= 5."""
    cells = {}
    full = 0
    for i, j in itertools.combinations(range(k), 2):
        for a in (0, 1):
            for b in (0, 1):
                cells[(i, j, a, b)] = 1 << len(cells)
    full = (1 << len(cells)) - 1
    masks = []
    for v in range(2 ** k):
        bits = [(v >> c_) & 1 for c_ in range(k)]
        mk = 0
        for i, j in itertools.combinations(range(k), 2):
            mk |= cells[(i, j, bits[i], bits[j])]
        masks.append(mk)
    for t in range(1, 2 ** k + 1):
        for combo in itertools.combinations(masks, t):
            u = 0
            for x_ in combo:
                u |= x_
            if u == full:
                return t
    return 2 ** k


# ---------------------------------------------------------------- dependency graph (g-graph, g-branch)


def adjacency(nodes, edges):
    ix = {n: i for i, n in enumerate(nodes)}
    A = [[0] * len(nodes) for _ in nodes]
    for a, b in edges:
        A[ix[a]][ix[b]] = 1
    return A


def mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]


def walks_matrix(A, d):
    n = len(A)
    M = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(d):
        M = mat_mul(M, A)
    return M


def bfs_levels(A, src):
    n = len(A)
    lev = {src: 0}
    frontier = [src]
    while frontier:
        nxt = []
        for u in frontier:
            for v in range(n):
                if A[u][v] and v not in lev:
                    lev[v] = lev[u] + 1
                    nxt.append(v)
        frontier = nxt
    return lev


def reach_set(A, src):
    lev = bfs_levels(A, src)
    return {v for v in lev if v != src}


def reach_set_blocked(A, src, blocked):
    n = len(A)
    seen = {src}
    stack = [src]
    while stack:
        u = stack.pop()
        for v in range(n):
            if A[u][v] and v not in seen and v not in blocked:
                seen.add(v)
                stack.append(v)
    return seen - {src}


def spectral_radius(A, iters: int = 4000) -> float:
    """Growth rate of walk counts; power iteration on A + I (removes periodicity), then minus 1."""
    n = len(A)
    B = [[A[i][j] + (1 if i == j else 0) for j in range(n)] for i in range(n)]
    x = [1.0] * n
    lam = 1.0
    for _ in range(iters):
        y = [sum(B[i][j] * x[j] for j in range(n)) for i in range(n)]
        lam = max(y)
        x = [v / lam for v in y]
    return lam - 1.0


def union_bound_expected(A, p: float, src: int, terms: int = 400) -> float:
    """Sum over d of p^d times the walks from src of length d to any node: row of (I - pA)^-1 summed."""
    n = len(A)
    v = [0.0] * n
    v[src] = 1.0
    tot = 0.0
    for d in range(1, terms + 1):
        v = [p * sum(v[i] * A[i][j] for i in range(n)) for j in range(n)]
        s = sum(v)
        tot += s
        if s < 1e-14:
            break
    return tot


def simulate_spread(A, p: float, src: int, n_rep: int, seed: int, blocked=()):
    rnd = random.Random(seed)
    n = len(A)
    sizes = []
    for _ in range(n_rep):
        hit = {src}
        frontier = [src]
        while frontier:
            nxt = []
            for u in frontier:
                for v in range(n):
                    if A[u][v] and v not in hit and v not in blocked and rnd.random() < p:
                        hit.add(v)
                        nxt.append(v)
            frontier = nxt
        sizes.append(len(hit) - 1)
    mean = sum(sizes) / n_rep
    var = sum((s - mean) ** 2 for s in sizes) / (n_rep - 1)
    return mean, math.sqrt(var / n_rep), sizes


def simulate_spread_paired(A, p: float, src: int, n_rep: int, seed: int, blocked):
    """Spread from src with and without the nodes in `blocked`, using the SAME edge draws in each replication
    (common random numbers).  Returns (mean unblocked, mean blocked, reduction 1 - blocked/unblocked, se of
    the reduction by the delta method on the paired differences)."""
    rnd = random.Random(seed)
    n = len(A)
    edges = [(u, v) for u in range(n) for v in range(n) if A[u][v]]
    su, sb = [], []
    for _ in range(n_rep):
        live = [[] for _ in range(n)]
        for u, v in edges:
            if rnd.random() < p:
                live[u].append(v)
        outs = []
        for blk in ((), tuple(blocked)):
            hit = {src}
            frontier = [src]
            while frontier:
                nxt = []
                for u in frontier:
                    for v in live[u]:
                        if v not in hit and v not in blk:
                            hit.add(v)
                            nxt.append(v)
                frontier = nxt
            outs.append(len(hit) - 1)
        su.append(outs[0])
        sb.append(outs[1])
    mu, mb = sum(su) / n_rep, sum(sb) / n_rep
    rr = mb / mu
    d = [b - rr * u for u, b in zip(su, sb)]
    se_r = math.sqrt(sum(x * x for x in d) / (n_rep - 1) / n_rep) / mu
    return mu, mb, 1.0 - rr, se_r


def extinction_prob(k: int, p: float) -> float:
    s = 0.0
    for _ in range(100000):
        s = (1.0 - p + p * s) ** k
    return s


def min_vertex_cut(A, src, targets, max_size, exclude=()):
    n = len(A)
    cand = [v for v in range(n) if v != src and v not in targets and v not in exclude]
    for size in range(1, max_size + 1):
        sols = []
        for c in itertools.combinations(cand, size):
            if not (set(targets) & reach_set_blocked(A, src, set(c))):
                sols.append(c)
        if sols:
            return size, sols
    return None


# ---------------------------------------------------------------- chain of models (h-chain)


def dlog(f, i: int, args, h: float = 1e-5) -> float:
    """Central difference of ln f with respect to ln x_i."""
    a1, a2 = list(args), list(args)
    a1[i] = args[i] * (1.0 + h)
    a2[i] = args[i] * (1.0 - h)
    return (math.log(f(*a1)) - math.log(f(*a2))) / (math.log(1.0 + h) - math.log(1.0 - h))


def activity(A0, lam, t):
    return A0 * (1.0 - math.exp(-lam * t))


def dose_rate(Gam, A, mu, x, r):
    return Gam * A * math.exp(-mu * x) / r ** 2


def thickness(Gam, A, mu, r, K):
    return math.log(Gam * A / (K * r * r)) / mu


def box_muller(rnd: random.Random):
    u1, u2 = rnd.random(), rnd.random()
    return math.sqrt(-2.0 * math.log(1.0 - u1)) * math.cos(2.0 * math.pi * u2)


# ---------------------------------------------------------------- exchange between tools (h-exchange)


def round_to(x: float, d: int) -> float:
    return math.floor(x * 10 ** d + 0.5) / 10 ** d


def trunc_to(x: float, d: int) -> float:
    return math.floor(x * 10 ** d) / 10 ** d


def float32_spacing(x: float) -> float:
    e = math.floor(math.log2(abs(x)))
    return 2.0 ** (e - 23)


# ---------------------------------------------------------------- clash detection (h-clash)


def norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def expected_clashes(n: int, v_over_V: float) -> float:
    """Cubes of side s in a periodic room: P(two overlap) = 8 s^3 / V = 8 v/V."""
    return math.comb(n, 2) * 8.0 * v_over_V


def clash_probability(gap: float, s1: float, s2: float) -> float:
    """Chance two faces nominally `gap` apart actually overlap, independent normal position errors."""
    return norm_cdf(-gap / math.sqrt(s1 * s1 + s2 * s2))


def count_clashes(centres, side: float, L: float):
    """Returns (naive pairs, pairs overlapping in x, true clashes) for cubes in a periodic cube of side L."""
    n = len(centres)

    def d(a, b):
        t = abs(a - b)
        return min(t, L - t)
    cx = cy = cz = 0
    for i in range(n):
        for j in range(i + 1, n):
            ox = d(centres[i][0], centres[j][0]) < side
            if ox:
                cx += 1
                if d(centres[i][1], centres[j][1]) < side and d(centres[i][2], centres[j][2]) < side:
                    cz += 1
    return n * (n - 1) // 2, cx, cz


# ---------------------------------------------------------------- tolerance (i-tolerance)


def sum_uniform_cdf(x: float, ts) -> float:
    """P(S <= x) for S = sum of independent uniforms on [-t_i, t_i], by inclusion-exclusion."""
    n = len(ts)
    W = sum(ts)
    tot = 0.0
    for eps in itertools.product((0, 1), repeat=n):
        a = x + W - sum(2.0 * t for e, t in zip(eps, ts) if e)
        if a > 0:
            tot += (-1) ** sum(eps) * a ** n
    den = math.factorial(n)
    for t in ts:
        den *= 2.0 * t
    return tot / den


def p_exceed(x: float, ts) -> float:
    return 2.0 * (1.0 - sum_uniform_cdf(x, ts))


def sigma_uniform_sum(ts, rho: float = 0.0) -> float:
    var = sum(t * t / 3.0 for t in ts)
    cross = sum(ts[i] * ts[j] / 3.0 for i in range(len(ts)) for j in range(i + 1, len(ts)))
    return math.sqrt(var + 2.0 * rho * cross)


def grid_convolution_cdf(x: float, ts, h: float = 0.005) -> float:
    """Numerical convolution on a grid (moving average of the cumulative), independent of the closed form."""
    W = sum(ts)
    N = int(round(W / h))
    size = 2 * N + 1
    f = [0.0] * size
    f[N] = 1.0
    for t in ts:
        k = int(round(t / h))
        pre = [0.0]
        for v in f:
            pre.append(pre[-1] + v)
        g = [0.0] * size
        for i in range(size):
            lo = max(0, i - k)
            hi = min(size - 1, i + k)
            g[i] = (pre[hi + 1] - pre[lo]) / (2 * k + 1)
        s = sum(g)
        f = [v / s for v in g]
    return sum(f[: int(round(x / h)) + N + 1])


# ---------------------------------------------------------------- as-built and turnover


def p_all_complete(c: float, m: int) -> float:
    return c ** m


def m_for_p(c: float, p: float) -> float:
    return math.log(p) / math.log(c)


def p_unrecorded(rate: float, weeks: float, capture: float) -> float:
    return 1.0 - math.exp(-rate * weeks * (1.0 - capture))


def topo_levels(packages, needs):
    lev = {}
    remaining = list(packages)
    while remaining:
        ready = [p for p in remaining if all(d in lev for d in needs.get(p, []))]
        if not ready:
            raise ValueError("cycle")
        for p in ready:
            lev[p] = 1 + max([lev[d] for d in needs.get(p, [])] or [0])
        remaining = [p for p in remaining if p not in lev]
    return lev


def count_linear_extensions(packages, needs) -> int:
    n = len(packages)
    ix = {p: i for i, p in enumerate(packages)}
    pre = [0] * n
    for p in packages:
        for d in needs.get(p, []):
            pre[ix[p]] |= 1 << ix[d]
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1 << n):
        if dp[mask] == 0:
            continue
        for i in range(n):
            if not (mask >> i) & 1 and (pre[i] & mask) == pre[i]:
                dp[mask | (1 << i)] += dp[mask]
    return dp[(1 << n) - 1]


# ---------------------------------------------------------------- additions of the v5 rewrite


def miss_all(mean: float, k: int, rho: float = 0.0) -> float:
    """E[(1-P)^k] when the chance P of seeing a fault differs from fault to fault: Beta with this mean and
    intra-class correlation rho; rho = 0 is one common chance, (1-mean)^k."""
    if rho <= 0.0:
        return (1.0 - mean) ** k
    s = 1.0 / rho - 1.0
    b = (1.0 - mean) * s
    r = 1.0
    for i in range(k):
        r *= (b + i) / (s + i)
    return r


def review_world(p_in, q, p_btw, other_btw, other_in, n, better=0.10, named=1.0, rho=0.0):
    """Share of faults left after n checks drawing by drawing, and after each remedy.  A share q of the
    faults lies BETWEEN drawings (chance p_btw), the rest IN one drawing (chance p_in).  The other kind of
    check sees them with other_btw and other_in; only a share `named` of the between-faults is of the kind
    it looks for, the rest it sees with p_btw like everybody."""
    def e(mean, k):
        return miss_all(mean, k, rho)
    btw, inn = q * e(p_btw, n), (1 - q) * e(p_in, n)
    seen = named * other_btw + (1 - named) * p_btw
    left = btw + inn
    rec = q * p_btw + (1 - q) * p_in
    six = q * e(p_btw, n + 1) + (1 - q) * e(p_in, n + 1)
    return dict(record=rec, product=(1 - rec) ** n, left=left, between=btw, inside=inn, same=six,
                train=btw + (1 - q) * e(min(0.99, p_in + better), n),
                other=btw * (1 - seen) + inn * (1 - other_in),
                swap=q * e(p_btw, n - 1) * (1 - seen) + (1 - q) * e(p_in, n - 1) * (1 - other_in),
                next_share=1 - six / left)


def misfits(sel: dict, fits: dict):
    """Pairs (item, edition, other item, edition) that do not belong together in the set sel."""
    bad = []
    for item, r in sel.items():
        for dep, ok in fits.get(item, {}).get(r, {}).items():
            if dep in sel and sel[dep] not in ok:
                bad.append((item, r, dep, sel[dep]))
    return bad


def fitting_sets(items, n_rev, fits):
    """All sets of one edition per item without a misfit, and the number of sets tried."""
    tot, good = 0, []
    for combo in itertools.product(*[range(1, n + 1) for n in n_rev]):
        tot += 1
        sel = dict(zip(items, combo))
        if not misfits(sel, fits):
            good.append(sel)
    return good, tot


def spread_exact(nodes, edges, p: float, src: str):
    """Every subset of live arrows, weighted: chance that each node is touched, and the distribution of the
    number of touched nodes other than src.  Arrows are independent."""
    ne = len(edges)
    ix = {n: i for i, n in enumerate(nodes)}
    pr = dict.fromkeys(nodes, 0.0)
    dist = [0.0] * len(nodes)
    w = [p ** k * (1 - p) ** (ne - k) for k in range(ne + 1)]
    ed = [(ix[a], ix[b]) for a, b in edges]
    for bits in range(1 << ne):
        adj = [0] * len(nodes)
        for i, (a, b) in enumerate(ed):
            if bits >> i & 1:
                adj[a] |= 1 << b
        seen = todo = 1 << ix[src]
        while todo:
            u = todo.bit_length() - 1
            todo &= ~(1 << u)
            new = adj[u] & ~seen
            seen |= new
            todo |= new
        ww = w[bin(bits).count("1")]
        for n, i in ix.items():
            if seen >> i & 1:
                pr[n] += ww
        dist[bin(seen).count("1") - 1] += ww
    return pr, dist


def simple_paths(nodes, edges, src, dst):
    out = {n: [b for a, b in edges if a == n] for n in nodes}
    res = []

    def go(u, path):
        if u == dst:
            res.append(path)
            return
        for v in out[u]:
            if v not in path:
                go(v, path + [v])
    go(src, [src])
    return res


def clash_list(density, lo, hi, s, margin):
    """Pairs evenly spread in model gap from lo to hi, density per mm; a pair touches when built if gap plus a
    normal error of standard deviation s is negative.  Returns flagged pairs (gap < margin), touching pairs
    in all, touching pairs that were flagged."""
    def touch(a, b):           # integral of Phi(-g/s) from a to b, closed form
        f = lambda z: z * norm_cdf(-z) - math.exp(-z * z / 2) / math.sqrt(2 * math.pi)
        return s * (f(b / s) - f(a / s))
    return density * (margin - lo), density * touch(lo, hi), density * touch(lo, margin)
