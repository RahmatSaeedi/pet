r"""Chapter 71 pure functions: dominance, weighted sums and their closed forms, flip distances, Dirichlet moments,
supply-loss arithmetic and the product count.  No input is stored here; every function takes its numbers.
Raw strings only (a backslash must never be written as an escape)."""
from __future__ import annotations

import math

import numpy as np


def Phi(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


# ------------------------------------------------------------------ dominance
def pareto_dominates(a, b, sense) -> bool:
    """True when option a is at least as good as b on every criterion and strictly better on at least one.
    sense[j] = +1 when a larger value is better, -1 when a smaller value is better."""
    better = False
    for x, y, s in zip(a, b, sense):
        if s * x < s * y - 1e-12:
            return False
        if s * x > s * y + 1e-12:
            better = True
    return better


def dominance_matrix(rows, sense):
    """matrix[i][j] = 1 when rows[i] dominates rows[j]."""
    n = len(rows)
    return [[1 if i != j and pareto_dominates(rows[i], rows[j], sense) else 0 for j in range(n)] for i in range(n)]


# ------------------------------------------------------------------ weighted sums
def totals(S, w):
    return np.asarray(S, dtype=float) @ np.asarray(w, dtype=float)


def diff_vector(S, i, j):
    S = np.asarray(S, dtype=float)
    return S[i] - S[j]


def flip_mass(d, w) -> float:
    """Least weight that must be MOVED (from the criterion with the
    largest d to the one with the smallest d) to bring D = d . w to
    zero: D / (d_max - d_min); None when the range is zero."""
    d = np.asarray(d, dtype=float)
    D = float(d @ np.asarray(w, dtype=float))
    rng = float(d.max() - d.min())
    return None if rng < 1e-12 else abs(D) / rng


def dirichlet_linear_moments(alpha, d):
    """Mean and standard deviation of d . W for W ~ Dirichlet(alpha) (exact moments)."""
    alpha = np.asarray(alpha, dtype=float)
    d = np.asarray(d, dtype=float)
    a0 = alpha.sum()
    mu = alpha / a0
    mean = float(d @ mu)
    var = (float((d ** 2) @ mu) - mean ** 2) / (a0 + 1.0)
    return mean, math.sqrt(var)


def p_group_exceeds(alpha_a: float, alpha_b: float) -> float:
    """EXACT P(W_a > W_b) when (W_a, W_b, rest) is Dirichlet(alpha_a, alpha_b, ...): by Dirichlet aggregation
    W_a / (W_a + W_b) is Beta(alpha_a, alpha_b), and W_a > W_b exactly when that ratio exceeds 1/2, so the answer is
    1 - I_{1/2}(alpha_a, alpha_b) (the regularised incomplete beta).  Valid for B against C because every B-C score
    difference is 0, +4 or -4, which makes the margin 4 (W_burden - W_reach)."""
    from scipy.special import betainc
    return float(1.0 - betainc(alpha_a, alpha_b, 0.5))


def dirichlet_p_positive(alpha, d, n, seed):
    """Sampled probability that d . W > 0, and the binomial standard error of that estimator."""
    rng = np.random.default_rng(seed)
    W = rng.dirichlet(np.asarray(alpha, dtype=float), n)
    p = float(((W @ np.asarray(d, dtype=float)) > 0).mean())
    return p, math.sqrt(p * (1.0 - p) / n)


def score_noise_p_positive(S, i, j, alpha, judged, half, n, seed):
    """P(total_i > total_j) when the weights are Dirichlet(alpha) and each JUDGED score of both options carries
    an independent uniform error of +-half.  judged: list of column indices."""
    rng = np.random.default_rng(seed)
    S = np.asarray(S, dtype=float)
    W = rng.dirichlet(np.asarray(alpha, dtype=float), n)
    Si = np.tile(S[i], (n, 1))
    Sj = np.tile(S[j], (n, 1))
    for c in judged:
        Si[:, c] += rng.uniform(-half, half, n)
        Sj[:, c] += rng.uniform(-half, half, n)
    D = ((Si - Sj) * W).sum(axis=1)
    p = float((D > 0).mean())
    return p, math.sqrt(p * (1.0 - p) / n)


# ------------------------------------------------------------------ supply loss
def lost_per_year(avail: float, per_day: float, work_days: int) -> float:
    """Patients without a dose in a year: (1 - availability) x working days x patients per day."""
    return (1.0 - avail) * work_days * per_day


def parallel(a_list):
    u = 1.0
    for a in a_list:
        u *= 1.0 - a
    return 1.0 - u


def two_with_ccf(a: float, beta: float) -> float:
    """Two identical sources with a beta-factor common cause: U = ((1-beta) U1)^2 + beta U1."""
    u1 = 1.0 - a
    return 1.0 - (((1.0 - beta) * u1) ** 2 + beta * u1)


def reactor_weekly_threshold(a_supplier: float, a_pair: float) -> float:
    """Weekly reactor availability a_r at which reactor + one supplier equals two suppliers:
    1 - (1 - a_r)(1 - a_supplier) = a_pair."""
    return 1.0 - (1.0 - a_pair) / (1.0 - a_supplier)


# ------------------------------------------------------------------ cost
def crf(r: float, n: int) -> float:
    g = (1.0 + r) ** n
    return r * g / (g - 1.0)


def cost_per_dose(capex_M, fixed_M, var, doses, r, life):
    return (capex_M * 1e6 * crf(r, life) + fixed_M * 1e6) / doses + var


def breakeven_doses(capexA, fixedA, varA, lifeA, capexB, fixedB, varB, lifeB, r):
    fa = capexA * 1e6 * crf(r, lifeA) + fixedA * 1e6
    fb = capexB * 1e6 * crf(r, lifeB) + fixedB * 1e6
    return (fb - fa) / (varA - varB)


# ------------------------------------------------------------------ product count
def has_route(route_text: str, kind: str) -> bool:
    """A cyclotron route is written (p,...) and a reactor route (n,...) in the route record."""
    return ("(p," in route_text) if kind == "cyclotron" else ("(n," in route_text)


def own_count(routes: dict, installations) -> tuple[int, int]:
    """(products the campus can make itself, products on the list) for a set of installations.
    routes: product -> (on_list, route_text, ...)."""
    on = [p for p, v in routes.items() if v[0]]
    own = [p for p in on if any(has_route(routes[p][1], k) for k in installations)]
    return len(own), len(on)
