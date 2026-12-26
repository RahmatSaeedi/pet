r"""Chapter 72 model: small formulas, each built in a lesson.  Pure functions, no input values here."""
from __future__ import annotations

import math
import random
from statistics import NormalDist

ND = NormalDist()
Phi, Phiinv = ND.cdf, ND.inv_cdf


# [start: shares]
def share(k, dt, half):
    """Activity needed at the first injection for patient k (k = 0 is the first), in units of one patient's amount."""
    return 2.0 ** (k * dt / half)


def total(n, dt, half):
    """Sum of the shares of n patients, one after another."""
    return sum(share(k, dt, half) for k in range(n))


def served(vial, dt, half, waiting):
    """How many of the waiting patients get the full amount from a vial that holds `vial` shares at the first injection."""
    n = 0
    while n < waiting and total(n + 1, dt, half) <= vial * (1 + 1e-12):
        n += 1
    return n
# [end: shares]


def walk(vial_MBq, doses, dt, half):
    """Second way for the puzzle: walk through the day, decay the vial, draw the amount.  Returns (full, left)."""
    a, n = vial_MBq, 0
    for d in doses:
        if a < d * (1 - 1e-12):
            return n, a
        a, n = (a - d) * math.exp(-math.log(2) * dt / half), n + 1
    return n, a


def interval_range(n, waiting, half):
    """Intervals (min) between which exactly n of `waiting` shares are filled when the vial holds `waiting` shares."""
    def root(k):                      # total(k, x) = waiting
        lo, hi = 0.0, 50 * half
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if total(k, mid, half) <= waiting else (lo, mid)
        return lo
    return root(n + 1), root(n)


def owners(a, b):
    """Chance that an item is taken by nobody, by exactly one side, by both (independent sides)."""
    return (1 - a) * (1 - b), a * (1 - b) + b * (1 - a), a * b


def p_over(margin, sd):
    """Chance that a value with standard deviation sd (same unit) exceeds the assumed one by more than the margin."""
    return 1 - Phi(margin / sd)


def conf(left, sd):
    """Chance that the money is enough: median at the base, `left` of the contingency not yet spent."""
    return Phi(left / sd)


def quad(sds):
    return math.sqrt(sum(s * s for s in sds))


def scanned(doses, slots):
    return sum(min(d, s) for d, s in zip(doses, slots))


def backlog(demand, people):
    """Person-weeks left over at the end of each week, until the list is empty."""
    out, b, w = [], 0, 0
    while w < len(demand) or b > 0:
        b = max(0, b + (demand[w] if w < len(demand) else 0) - people)
        out.append(b)
        w += 1
    return out


def crew_bound(demand, people):
    """Lower bound on the time: w0 weeks, then all the work that comes later divided by the people."""
    return max(w + sum(demand[w:]) / people for w in range(len(demand)))


def posterior(prior, p_fault, p_good=1.0):
    """Chance that the fault is there although the check was passed."""
    return prior * p_fault / (prior * p_fault + (1 - prior) * p_good)


def n_eff(n, rho):
    """Number of independent readers whose mean is as good as that of n readers with correlation rho."""
    return n / (1 + (n - 1) * rho)


def sigma_from_band(low, high, p):
    """Lognormal sigma of a band -low/+high (fractions) that holds the share p."""
    return math.log((1 + high) / (1 + low)) / (2 * Phiinv((1 + p) / 2))


def minutes(t):
    h, m = t.split(":")
    return 60 * int(h) + int(m)


def clock(m):
    return f"{int(m) // 60}:{int(m) % 60:02d}"


def rng(seed):
    return random.Random(seed)
