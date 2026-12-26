"""Chapter 40 model: the small closed forms of the framework chapter.

Every function is pure (no file reading) so the tests can check it by hand.
The numbers that drive them are teaching values (register group ch40, tag c);
none is a regulatory criterion and none is a statement about adequacy."""
from __future__ import annotations

import math


# ---- evidence chain (lessons e-chain, e-case; derivation k-chain) -------------
def chain_product(ps) -> float:
    """Confidence in a conjunction of INDEPENDENT links: the product."""
    out = 1.0
    for x in ps:
        out *= x
    return out


def chain_bonferroni(ps) -> float:
    """Distribution-free lower bound for a conjunction (union bound):
    max(0, 1 - sum(1 - p_i)). Valid for any dependence between links."""
    return max(0.0, 1.0 - sum(1.0 - x for x in ps))


def chain_weakest(ps) -> float:
    """Upper bound of the conjunction: it cannot exceed its weakest link."""
    return min(ps)


def redundant_support(ps) -> float:
    """Confidence that AT LEAST ONE of several INDEPENDENT arguments holds:
    1 - prod(1 - p_i). Collapses to max(p_i) when the arguments share a flaw."""
    out = 1.0
    for x in ps:
        out *= 1.0 - x
    return 1.0 - out


# ---- graded approach (lesson e-graded; derivation k2) ---------------------
def rigor_optimum(h: float, k: float, c: float) -> float:
    """Minimise C(d) = c d + H exp(-k d)  ->  d* = ln(k H / c) / k, or 0 if kH <= c."""
    if k * h <= c:
        return 0.0
    return math.log(k * h / c) / k


def rigor_cost(d: float, h: float, k: float, c: float) -> float:
    return c * d + h * math.exp(-k * d)


# ---- defence in depth with common cause (derivation k3) -------------------
def levels_fail_independent(q: float, n: int) -> float:
    return q ** n


def levels_fail_beta(q: float, n: int, beta: float) -> float:
    """Beta-factor model. Each level fails with probability q; a fraction beta of
    that probability comes from one cause shared by all levels (probability beta q,
    which defeats every level at once), the rest (1 - beta) q is independent.
    P(all fail) = 1 - (1 - beta q) (1 - ((1 - beta) q)^n)."""
    shared = beta * q
    indep = ((1.0 - beta) * q) ** n
    return 1.0 - (1.0 - shared) * (1.0 - indep)


# ---- periodic safety review interval (lesson h-interval; derivation k-psr) --------
def psr_cost_rate(t: float, r: float, a: float, lam: float) -> float:
    """Average yearly cost of a review every T years: R/T (review cost) plus
    a lam T / 2 (mean cost of changes that wait unreviewed)."""
    return r / t + a * lam * t / 2.0


def psr_optimum(r: float, a: float, lam: float) -> float:
    return math.sqrt(2.0 * r / (a * lam))


# ---- review rounds (lesson g-review; derivation k5) -----------------------
def review_total(q0: float, rho: float, rounds: int | None = None) -> float:
    """Questions over all rounds: q0 (1 + rho + rho^2 + ...) = q0 / (1 - rho)
    for unlimited rounds, or the partial sum for a finite number."""
    if rounds is None:
        return q0 / (1.0 - rho)
    return q0 * (1.0 - rho ** rounds) / (1.0 - rho)


def review_rounds_to_residual(q0: float, rho: float, floor: float) -> int:
    """Smallest n with q0 rho^(n-1) < floor (the questions of round n)."""
    n = 1
    while q0 * rho ** (n - 1) >= floor:
        n += 1
    return n


# ---- inspection sampling (lesson g-inspect) -------------------------------
def detect_probability(f: float, n: int) -> float:
    """P(at least one nonconforming item among n sampled), large population,
    nonconforming fraction f: 1 - (1 - f)^n."""
    return 1.0 - (1.0 - f) ** n


def sample_for_detection(f: float, target: float) -> int:
    return math.ceil(math.log(1.0 - target) / math.log(1.0 - f))


def detect_finite(total: int, bad: int, n: int) -> float:
    """P(at least one of the bad items in a random sample of n out of total),
    counted exactly: 1 - C(total - bad, n) / C(total, n)."""
    return 1.0 - math.comb(total - bad, n) / math.comb(total, n)


def sample_with_one_bad(f: float, target: float) -> int:
    """Smallest n for which a sample with exactly one nonconforming item still
    rejects the share f: (1-f)^n + n f (1-f)^(n-1) <= 1 - target."""
    n = 1
    while (1 - f) ** n + n * f * (1 - f) ** (n - 1) > 1.0 - target:
        n += 1
    return n


def sample_finite(total: int, bad: int, target: float) -> int:
    n = 1
    while detect_finite(total, bad, n) < target:
        n += 1
    return n


# ---- margin allowance (lesson f-olc), normalised variable ------------------
def allowance_rss(parts) -> float:
    return math.sqrt(sum(x * x for x in parts))


def allowance_correlated(parts, r: float) -> float:
    """sqrt(sum s_i^2 + 2 sum_{i<j} r s_i s_j) with one correlation r for all pairs."""
    v = sum(x * x for x in parts)
    for i, a in enumerate(parts):
        for b in parts[i + 1:]:
            v += 2.0 * r * a * b
    return math.sqrt(v)


def allowance_linear(parts) -> float:
    return sum(parts)


def allowance(scatter, one_way, k: float = 1.0) -> float:
    """Errors that scatter to both sides are added in squares and taken k standard
    deviations far; a shift whose direction is known is added as it is."""
    return k * allowance_rss(scatter) + sum(one_way)


# ---- nonconformance cost (lesson g-mgmt) ----------------------------------
def expected_cost(mult, catch, intro_stage: int = 0) -> float:
    """Expected relative cost of one nonconformance introduced at stage
    intro_stage: it is caught at stage s with probability catch (if it survives
    to s) and then costs mult[s]; if never caught it costs mult[-1] x 2."""
    surv = 1.0
    total = 0.0
    for s in range(intro_stage, len(mult)):
        total += surv * catch[s] * mult[s]
        surv *= 1.0 - catch[s]
    return total + surv * 2.0 * mult[-1]


# ---- evidence maturity (lesson c-stages) -----------------------------------
def increments(maturity) -> list:
    out, prev = [], 0.0
    for x in maturity:
        out.append(x - prev)
        prev = x
    return out


def rev_count(life_years: float, interval_years: float) -> float:
    return life_years / interval_years
