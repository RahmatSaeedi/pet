r"""Chapter 67 model: the ARITHMETIC OF GOVERNANCE.

Every function counts or computes something about a PROGRAMME: items per grade, requirement lists, reviews,
organisations, agreements, exercises on paper, findings, copies of a document.  Nothing here models protection,
detection, delay, a response or an emergency action.  All inputs are teaching values (register group govern67,
A-1320 ... A-1339).  Raw strings only.
"""
from __future__ import annotations

import itertools
import math


# ---------------------------------------------------------------- normal helpers
def Phi(x: float) -> float:
    """Standard normal cumulative distribution."""
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def simpson(f, a: float, b: float, n: int = 400) -> float:
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


# ---------------------------------------------------------------- c-why: grading and effort
# [start: alloc]
def allocate(w, n, tau, E):
    """Minimise sum n_g w_g exp(-e_g/tau), sum n_g e_g = E, e_g >= 0."""
    order = sorted(range(len(w)), key=lambda g: -w[g])
    for m in range(len(w), 0, -1):    # try the m heaviest grades as active
        act = order[:m]
        s = sum(n[g] * math.log(w[g]) for g in act)
        ln_mu = (s - E / tau) / sum(n[g] for g in act)
        if all(math.log(w[g]) > ln_mu for g in act):
            e = [0.0] * len(w)
            for g in act:
                e[g] = tau * (math.log(w[g]) - ln_mu)
            return e, math.exp(ln_mu), act
    raise ValueError("no active set")
# [end: alloc]


def exposure(w, n, tau, e):
    return sum(n[g] * w[g] * math.exp(-e[g] / tau) for g in range(len(w)))


def uniform_alloc(n, E):
    return [E / sum(n)] * len(n)


def equal_exposure_alloc(w, n, tau, E):
    """Every item ends with the same exposure x: e_g = tau ln(w_g/x); x from the budget."""
    ln_x = (sum(n[g] * math.log(w[g]) for g in range(len(w))) - E / tau) / sum(n)
    return [tau * (math.log(w[g]) - ln_x) for g in range(len(w))]


# ---------------------------------------------------------------- c-categ: categorisation under uncertainty
def p_wrong_side(c_true: float, edge: float, sigma_ln: float, k: float = 1.0) -> float:
    """P(assessed index times k falls on the other side of the edge than the true index does)."""
    d = math.log(c_true * k / edge)
    return Phi(-abs(d) / sigma_ln) if d != 0 else 0.5


def grade_of(c: float, edges) -> int:
    """0 = the highest-consequence grade (index above the last edge), len(edges) = the lowest."""
    g = len(edges)
    for i in range(len(edges) - 1, -1, -1):
        if c >= edges[i]:
            g = len(edges) - 1 - i
            break
    return g


def misgrade_rates(edges, sigma_ln, k, c_lo, c_hi, n=2000):
    """Over a log-uniform population: P(under-graded), P(over-graded) for the rule 'assess, multiply by k'."""
    lo, hi = math.log(c_lo), math.log(c_hi)
    under = over = 0.0
    h = (hi - lo) / n
    for i in range(n):
        x = lo + (i + 0.5) * h
        g_true = grade_of(math.exp(x), edges)
        # distribution of the assigned grade: P(ln c_assessed + ln k > ln edge_j) for each edge
        # assigned index class = number of edges exceeded
        cum = [Phi((x + math.log(k) - math.log(e)) / sigma_ln) for e in edges]   # P(assigned index >= edge_j)
        probs = []   # P(assigned grade = g), g = 0 highest ... len(edges) lowest
        # grade 0: index >= last edge
        probs.append(cum[-1])
        for j in range(len(edges) - 1, 0, -1):
            probs.append(cum[j - 1] - cum[j])
        probs.append(1.0 - cum[0])
        under += sum(probs[g] for g in range(g_true + 1, len(probs))) * h
        over += sum(probs[g] for g in range(0, g_true)) * h
    span = hi - lo
    return under / span, over / span


# ---------------------------------------------------------------- c-sets: nested requirement sets
def nested_violations(sets):
    """Pairs (higher grade i, lower grade j>i) and the elements of the lower set missing from the higher."""
    out = []
    for i in range(len(sets) - 1):
        for j in range(i + 1, len(sets)):
            miss = sorted(set(sets[j]) - set(sets[i]))
            if miss:
                out.append((i, j, miss))
    return out


def element_instances(sets, n):
    return sum(len(sets[g]) * n[g] for g in range(len(sets)))


# ---------------------------------------------------------------- c-assure: effectiveness drift and review interval
def mean_effectiveness(lam: float, T: float) -> float:
    """Average over one interval of exp(-lam t) after a review that restores effectiveness to 1."""
    return (1.0 - math.exp(-lam * T)) / (lam * T)


def loss_rate(lam, T, cost, L):
    return L * (1.0 - mean_effectiveness(lam, T)) + cost / T


def best_interval(lam, cost, L, lo=0.05, hi=10.0):
    """Golden-section minimum of loss_rate over T."""
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c1, d1 = b - g * (b - a), a + g * (b - a)
    while b - a > 1e-10:
        if loss_rate(lam, c1, cost, L) < loss_rate(lam, d1, cost, L):
            b, d1 = d1, c1
            c1 = b - g * (b - a)
        else:
            a, c1 = c1, d1
            d1 = a + g * (b - a)
    return 0.5 * (a + b)


def interval_for_target(lam, target):
    """Longest T with mean effectiveness >= target (bisection; the mean is decreasing in T)."""
    lo, hi = 1e-6, 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mean_effectiveness(lam, mid) >= target:
            lo = mid
        else:
            hi = mid
    return lo


# ---------------------------------------------------------------- d-conflict
def p_no_conflict(pairs: int, q: float) -> float:
    return (1.0 - q) ** pairs


def remaining_after(E0: float, r: float, stages: int) -> float:
    return E0 * (1.0 - r) ** stages


def rework_effort(E0, r, mult):
    """Expected rework effort when each stage finds a conflict with probability r and the fix costs mult[s]."""
    left, tot, found = E0, 0.0, []
    for s, mu in enumerate(mult):
        f = left * r
        found.append(f)
        tot += f * mu
        left -= f
    return tot, found, left


# ---------------------------------------------------------------- d-priority
def transitive_share(n: int) -> float:
    """Share of all 2^(n(n-1)/2) pairwise-decision tables that are a strict ordering (no cycle)."""
    return math.factorial(n) / 2 ** (n * (n - 1) // 2)


def find_cycle(nodes, wins):
    """Return one directed cycle (list of nodes) in the 'beats' relation, or None (depth-first search)."""
    adj = {v: [] for v in nodes}
    for a, b in wins:
        adj[a].append(b)
    state = {v: 0 for v in nodes}
    stack = []

    def dfs(v):
        state[v] = 1
        stack.append(v)
        for u in adj[v]:
            if state[u] == 1:
                return stack[stack.index(u):] + [u]
            if state[u] == 0:
                r = dfs(u)
                if r:
                    return r
        stack.pop()
        state[v] = 2
        return None

    for v in nodes:
        if state[v] == 0:
            r = dfs(v)
            if r:
                return r
    return None


def score_order(nodes, wins):
    """Wins per node; a strict ordering has scores {n-1, n-2, ..., 0}."""
    sc = {v: 0 for v in nodes}
    for a, _ in wins:
        sc[a] += 1
    return sc


# ---------------------------------------------------------------- d-change
def route_escape(a: float, c_board: float) -> float:
    """A true interface change is missed by the originator's form and then by the board."""
    return (1.0 - a) * (1.0 - c_board)


def form_flow(N, phi, a, f, c_board):
    true_n = N * phi
    other_n = N * (1.0 - phi)
    flagged_true = true_n * a
    flagged_false = other_n * f
    flagged = flagged_true + flagged_false
    esc = route_escape(a, c_board)
    return {"true": true_n, "flagged": flagged, "precision": flagged_true / flagged if flagged else float("nan"),
            "escape": esc, "unrouted": true_n * esc}


# ---------------------------------------------------------------- e-basis
def band_of(d: float, edges) -> int:
    """0 = highest band (index >= last edge), len(edges) = lowest."""
    return grade_of(d, edges)


def p_band_misassigned(d_true, edges, sigma_ln):
    g = grade_of(d_true, edges)
    cum = [Phi((math.log(d_true) - math.log(e)) / sigma_ln) for e in edges]
    probs = [cum[-1]] + [cum[j - 1] - cum[j] for j in range(len(edges) - 1, 0, -1)] + [1.0 - cum[0]]
    return 1.0 - probs[g], probs


# ---------------------------------------------------------------- e-roster
def p_role_filled(a: float, n: int, need: int = 1) -> float:
    """P(at least `need` of n independently available persons)."""
    return sum(math.comb(n, j) * a ** j * (1 - a) ** (n - j) for j in range(need, n + 1))


def n_for_role(a, target, need=1, n_max=40):
    for n in range(need, n_max):
        if p_role_filled(a, n, need) >= target:
            return n
    return None


def p_org_filled(a, ns, needs):
    p = 1.0
    for n, k in zip(ns, needs):
        p *= p_role_filled(a, n, k)
    return p


# ---------------------------------------------------------------- e-notify
def tree_times(N: int, b: int, tau: float):
    """Arrival time of every party when the source and every informed party call b children one after another.
    Parties are numbered 0 (source) ... N-1; children of i are b i+1 ... b i+b (heap numbering)."""
    t = [0.0] * N
    for i in range(N):
        for j in range(1, b + 1):
            c = b * i + j
            if c < N:
                t[c] = t[i] + j * tau
    return t


def tree_depth(N: int, b: int) -> int:
    """Number of levels below the source: the depth of the last node N-1 in the heap numbering."""
    best = 0
    for node in range(1, N):
        d, x = 0, node
        while x > 0:
            x = (x - 1) // b
            d += 1
        best = max(best, d)
    return best


def p_reached_tree(N: int, b: int, p: float) -> float:
    """Expected share of parties reached when a failed call strands the subtree below it (no redundancy)."""
    depth = [0] * N
    for i in range(N):
        for j in range(1, b + 1):
            c = b * i + j
            if c < N:
                depth[c] = depth[i] + 1
    return sum(p ** depth[i] for i in range(N)) / N


def retry_success(p: float, attempts: int) -> float:
    return 1.0 - (1.0 - p) ** attempts


def greedy_last(N: int, b, tau: float) -> float:
    """Dynamic calling: every informed party calls the next uncalled party each tau, at most b calls each
    (b = None: no limit).  Returns the time at which the last of N parties is informed."""
    informed = [0.0]          # arrival times of informed parties
    calls = [0]               # calls each has made
    nxt_free = [0.0]          # time at which each can place its next call
    t_end = 0.0
    while len(informed) < N:
        # the party that can call earliest
        cand = [i for i in range(len(informed)) if b is None or calls[i] < b]
        i = min(cand, key=lambda k: nxt_free[k])
        t = nxt_free[i] + tau
        informed.append(t)
        calls.append(0)
        nxt_free.append(t)
        calls[i] += 1
        nxt_free[i] = t
        t_end = max(t_end, t)
    return t_end


# ---------------------------------------------------------------- e-cover
def coverage_counts(K, drill_fn, per_year, years):
    cnt = [0] * K
    for fs, k in zip(drill_fn, per_year):
        for f in fs:
            cnt[f] += k * years
    return cnt


def expected_random_cover(K: int, m: int, n: int) -> float:
    """Expected number of functions touched by n drills that each pick a random m-subset of K."""
    return K * (1.0 - (1.0 - m / K) ** n)


def p_all_covered_random(K, m, n):
    """P(every function touched at least once) by inclusion-exclusion over uncovered sets."""
    tot = 0.0
    for j in range(K + 1):
        tot += (-1) ** j * math.comb(K, j) * (math.comb(K - j, m) / math.comb(K, m)) ** n
    return tot


def exact_min_cover(universe, sets):
    U = set(universe)
    for r in range(1, len(sets) + 1):
        for comb in itertools.combinations(range(len(sets)), r):
            if set().union(*[set(sets[i]) for i in comb]) >= U:
                return list(comb)
    return None


# ---------------------------------------------------------------- e-calendar
def loads(periods, effort, offsets, horizon):
    out = [0.0] * horizon
    for P, e, o in zip(periods, effort, offsets):
        for t in range(o, horizon, P):
            out[t] += e
    return out


def lcm_all(xs):
    r = 1
    for x in xs:
        r = r * x // math.gcd(r, x)
    return r


def level_offsets(periods, effort):
    """Exhaustive search for the offsets that minimise the peak quarterly load over one full cycle."""
    H = lcm_all(periods)
    best = None
    for off in itertools.product(*[range(P) for P in periods]):
        ld = loads(periods, effort, off, H)
        key = (max(ld), sum(x * x for x in ld))
        if best is None or key < best[0]:
            best = (key, off, ld)
    return best[1], best[2]


# ---------------------------------------------------------------- e-learn
def backlog_series(f_new, c, r, B0, periods):
    B = [B0]
    for _ in range(periods):
        B.append((1.0 - c * (1.0 - r)) * B[-1] + f_new)
    return B


def backlog_fixed_point(f_new, c, r):
    """B* = f / (c (1 - r)) for the recurrence B' = (1 - c(1-r)) B + f."""
    return f_new / (c * (1.0 - r))


def overdue_share(c, T_due):
    return (1.0 - c) ** T_due


# ---------------------------------------------------------------- f-pairs and RACI
def raci_check(rows):
    """Per function: number of A, number of R; per organisation: counts of A and R."""
    bad_A, no_exec = [], []
    for i, s in enumerate(rows):
        if s.count("A") != 1:
            bad_A.append((i, s.count("A")))
        if s.count("A") + s.count("R") == 0:
            no_exec.append(i)
    return bad_A, no_exec


def implied_pairs(rows):
    """Unordered organisation pairs that must work together: one executes (A or R), the other executes or is
    consulted (A, R or C), in at least one function."""
    n = len(rows[0])
    pairs = set()
    for s in rows:
        for x in range(n):
            for y in range(x + 1, n):
                a, b = s[x], s[y]
                if (a in "AR" and b in "ARC") or (b in "AR" and a in "ARC"):
                    pairs.add((x, y))
    return sorted(pairs)


def pair_count(n: int) -> int:
    return n * (n - 1) // 2


# ---------------------------------------------------------------- f-relay
def p_intact(loss: float, m_fields: int, k_hand: int, readback: float = 0.0) -> float:
    eff = loss * (1.0 - readback)
    return (1.0 - eff) ** (m_fields * k_hand)


# ---------------------------------------------------------------- f-command
def fsm_checks(states, events, holders, table):
    n, E = len(states), len(events)
    defined = [(s, e) for s in range(n) for e in range(E) if table[s][e] >= 0]
    undefined = [(s, e) for s in range(n) for e in range(E) if table[s][e] < 0]
    reach, frontier = {0}, [0]
    while frontier:
        s = frontier.pop()
        for e in range(E):
            t = table[s][e]
            if t >= 0 and t not in reach:
                reach.add(t)
                frontier.append(t)
    # can each state get back to the recovery state or normal?
    def can_reach(src, targets):
        seen, st = {src}, [src]
        while st:
            s = st.pop()
            if s in targets:
                return True
            for e in range(E):
                t = table[s][e]
                if t >= 0 and t not in seen:
                    seen.add(t)
                    st.append(t)
        return False
    stuck = [s for s in range(n) if not can_reach(s, {0})]
    handover = [(s, e, table[s][e]) for s, e in defined if holders[s] != holders[table[s][e]]]
    return {"defined": defined, "undefined": undefined, "unreachable": sorted(set(range(n)) - reach),
            "cannot_return": stuck, "handovers": handover}


# ---------------------------------------------------------------- f-joint
def pairs_in(group):
    return {tuple(sorted(p)) for p in itertools.combinations(group, 2)}


def joint_min_cover(n_orgs, need_pairs, max_orgs, c0, c1, by="count"):
    """Exact minimum number (by='count', ties broken by cost) or cost (by='cost') of exercises of at most
    max_orgs organisations that jointly cover every needed pair: branch and bound on the first uncovered pair."""
    need = sorted(set(need_pairs))
    cands = []
    for r in range(2, max_orgs + 1):
        for g in itertools.combinations(range(n_orgs), r):
            cov = frozenset(p for p in pairs_in(g) if p in set(need))
            if cov:
                cands.append((g, cov, c0 + c1 * r))
    best = [None]

    def key(path):
        cost = sum(c0 + c1 * len(g) for g in path)
        return (len(path), cost) if by == "count" else (cost, len(path))

    def rec(left, path):
        if best[0] is not None and key(path) >= best[0][0]:
            return
        if not left:
            best[0] = (key(path), list(path))
            return
        p0 = min(left)
        for g, cov, _ in cands:
            if p0 in cov:
                path.append(g)
                rec(left - cov, path)
                path.pop()

    rec(frozenset(need), [])
    if best[0] is None:
        return None
    path = best[0][1]
    return (len(path), sum(c0 + c1 * len(g) for g in path), path)


# ---------------------------------------------------------------- the puzzle: exercises, attendance, pairs
def attendance(v, rooms):
    return [sum(x in r for r in rooms) for x in range(v)]


def meetings(v, rooms):
    """Number of exercises in which each pair was in the room together."""
    return {p: sum(p[0] in r and p[1] in r for r in rooms) for p in itertools.combinations(range(v), 2)}


def forced_meetings(a: int, b: int, n: int) -> int:
    """Two organisations present in a and in b of n exercises met at least this many times."""
    return max(0, a + b - n)


def min_cover_all(v: int, k: int):
    """Exact fewest rooms of k that hold every pair of v organisations at least once (depth-first search)."""
    blocks = [(g, frozenset(itertools.combinations(g, 2))) for g in itertools.combinations(range(v), k)]
    per = pair_count(k)

    def rec(left, depth):
        if not left:
            return []
        if depth * per < len(left):
            return None
        p = min(left)
        for g, cov in blocks:
            if p in cov:
                r = rec(left - cov, depth - 1)
                if r is not None:
                    return [g] + r
        return None

    n = math.ceil(pair_count(v) / per)
    while True:
        r = rec(frozenset(itertools.combinations(range(v), 2)), n)
        if r is not None:
            return r
        n += 1


def cover_bounds(v: int, k: int):
    """Two hand bounds: by pairs, and by the seats each organisation needs."""
    return math.ceil(pair_count(v) / pair_count(k)), math.ceil(v * math.ceil((v - 1) / (k - 1)) / k)


# ---------------------------------------------------------------- grading with another law; the best cautious factor
def left_law(kind, e, tau):
    return math.exp(-e / tau) if kind == "exp" else (1.0 + e / tau) ** -float(kind)


def best_k(cost_under: float, cost_over: float, sigma_ln: float) -> float:
    """Raise the grade when P(true index above the border) > c_over/(c_over + c_under): multiply by exp(z sigma)."""
    from statistics import NormalDist
    return math.exp(NormalDist().inv_cdf(cost_under / (cost_under + cost_over)) * sigma_ln)


# ---------------------------------------------------------------- calendar: can two duties be kept apart
def always_collide(P1: int, P2: int) -> bool:
    """With a common factor of 1 two duties fall together once in every P1 P2 steps, whatever the offsets."""
    return math.gcd(P1, P2) == 1


# ---------------------------------------------------------------- majority of three orderings
def majority_wins(orders):
    """orders: lists of ranks (0 best) of n classes; returns the pairs (winner, loser) by majority."""
    n = len(orders[0])
    out = []
    for a, b in itertools.combinations(range(n), 2):
        s = sum(o[a] < o[b] for o in orders)
        out.append((a, b) if 2 * s > len(orders) else (b, a))
    return out
