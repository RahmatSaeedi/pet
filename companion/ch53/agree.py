"""Chapter 53, the puzzle: three chambers agree and all three are wrong.

A TEACHING model on invented numbers (register A-1048, tag c). Every chamber shows

    reading = true value x product over the shared causes (1 - share) x (1 + own error)

The shared causes act on all three chambers alike; the own errors are separate.
Pure functions; the lesson program and the tests call them."""
from __future__ import annotations

import itertools
import math

import common as c

A = c.data.reg("ictl.agreement")
CAUSES = list(A["shares_pct"])                       # order of the register
SHARE = {k: v / 100.0 for k, v in A["shares_pct"].items()}
OWN = [x / 100.0 for x in A["own_pct"]]
LIMIT = A["wrong_limit_pct"] / 100.0
SPREAD = A["agree_limit_pct"] / 100.0


def shared_factor(present) -> float:
    f = 1.0
    for k in present:
        f *= 1.0 - SHARE[k]
    return f


def readings(present, true=100.0, differ=None):
    """Three readings. `differ` = {chamber index: set of causes that this chamber does not share}."""
    out = []
    for i, e in enumerate(OWN):
        mine = [k for k in present if not (differ and k in differ.get(i, ()))]
        out.append(true * shared_factor(mine) * (1.0 + e))
    return out


def median(x):
    return sorted(x)[len(x) // 2]


def spread(x) -> float:
    """Largest minus smallest, over the median."""
    return (max(x) - min(x)) / median(x)


def error(present) -> float:
    """Common relative error of the group (own errors left out)."""
    return shared_factor(present) - 1.0


def wrong(present, limit=LIMIT) -> bool:
    return abs(error(present)) > limit


def subsets():
    for n in range(len(CAUSES) + 1):
        yield from itertools.combinations(CAUSES, n)


def verdict(limit=LIMIT) -> dict:
    """For each cause: needed (without it the group is not wrong) and enough alone."""
    full = tuple(CAUSES)
    if not wrong(full, limit):
        return {}
    return {k: {"needed": not wrong([x for x in full if x != k], limit),
                "enough_alone": wrong([k], limit)} for k in CAUSES}


def verdict_range():
    """Range of the limit for which the wrong subsets are exactly those with both big causes."""
    big = set(CAUSES[:2])
    lo = max(abs(error(s)) for s in subsets() if not big <= set(s))
    hi = min(abs(error(s)) for s in subsets() if big <= set(s))
    return lo, hi


def rss():
    return math.sqrt(sum(v * v for v in SHARE.values()))
