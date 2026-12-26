"""Radioactive decay, back-calculation through a process chain, Bateman chains.

All times in one unit per call (the caller chooses: min, h or s); decay
constants then carry the inverse of that unit.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

LN2 = math.log(2.0)


def lam(t_half: float) -> float:
    """Decay constant from a half-life (same time unit, inverted)."""
    if t_half <= 0:
        raise ValueError("half-life must be positive")
    return LN2 / t_half


def decay_factor(t: float, t_half: float) -> float:
    """Fraction of the activity left after time t: exp(-lambda t)."""
    return math.exp(-lam(t_half) * t)


def decay(a0: float, t: float, t_half: float) -> float:
    return a0 * decay_factor(t, t_half)


def correct_to(a: float, dt: float, t_half: float) -> float:
    """Activity dt EARLIER than the measured value a (decay correction)."""
    return a / decay_factor(dt, t_half)


@dataclass(frozen=True)
class Stage:
    """One step of the chain from end of bombardment to injection.

    duration -- time the step takes (decay happens during it)
    yield_   -- fraction of the activity that leaves the step, decay excluded
                (1.0 for a pure delay such as transport or waiting)
    name     -- label for printed tables
    """
    name: str
    duration: float
    yield_: float = 1.0


def chain_factor(stages: list[Stage], t_half: float) -> float:
    """Overall fraction of A_EOB that reaches the end of the chain.

    F = prod(yield_i) * exp(-lambda * sum(duration_i)).
    """
    f = 1.0
    for s in stages:
        if not 0.0 < s.yield_ <= 1.0:
            raise ValueError(f"stage {s.name!r}: yield must be in (0, 1]")
        if s.duration < 0:
            raise ValueError(f"stage {s.name!r}: negative duration")
        f *= s.yield_ * decay_factor(s.duration, t_half)
    return f


def back_calculate(a_end: float, stages: list[Stage], t_half: float) -> float:
    """Activity needed at the START of the chain to deliver a_end at the
    end."""
    return a_end / chain_factor(stages, t_half)


def chain_table(a_start: float, stages: list[Stage], t_half: float):
    """[(name, t_cumulative, activity_after_stage)] walking forward."""
    rows, a, t = [], a_start, 0.0
    for s in stages:
        a = a * s.yield_ * decay_factor(s.duration, t_half)
        t += s.duration
        rows.append((s.name, t, a))
    return rows


def decay_corrected_yield(a_out: float, a_in: float, dt: float,
                          t_half: float) -> float:
    """Yield with the decay during dt removed: (a_out / a_in) * exp(lambda dt)."""
    return a_out / a_in / decay_factor(dt, t_half)


# --------------------------------------------------------------------------
# Parent -> daughter
# --------------------------------------------------------------------------

def daughter_activity(a1_0: float, l1: float, l2: float, t, b: float = 1.0,
                      a2_0: float = 0.0):
    """Two-member Bateman solution for the DAUGHTER activity A2(t).

    a1_0 parent activity at t=0, l1/l2 decay constants, b branching fraction
    of parent decays that feed the daughter, a2_0 daughter activity at t=0.
    Works for scalar or numpy t. l1 == l2 uses the limiting form.
    """
    t = np.asarray(t, dtype=float)
    if math.isclose(l1, l2, rel_tol=1e-12):
        grow = b * a1_0 * l2 * t * np.exp(-l2 * t)
    else:
        grow = b * a1_0 * l2 / (l2 - l1) * (np.exp(-l1 * t) - np.exp(-l2 * t))
    out = grow + a2_0 * np.exp(-l2 * t)
    return float(out) if out.ndim == 0 else out


def t_max_daughter(l1: float, l2: float) -> float:
    """Time of maximum daughter activity from a pure parent (A2(0)=0)."""
    if math.isclose(l1, l2, rel_tol=1e-12):
        return 1.0 / l1
    return math.log(l2 / l1) / (l2 - l1)


def equilibrium_ratio(l1: float, l2: float, b: float = 1.0) -> float:
    """Transient-equilibrium activity ratio A2/A1 = b * l2 / (l2 - l1) (l2 > l1)."""
    if l2 <= l1:
        raise ValueError("no equilibrium: daughter lives longer than parent")
    return b * l2 / (l2 - l1)


# --------------------------------------------------------------------------
# General chains
# --------------------------------------------------------------------------

def bateman_analytic(lams: list[float], n1_0: float, t, branch: list[float] | None = None):
    """Number of atoms of every member of a linear chain 1 -> 2 -> ... -> n.

    lams   -- decay constants (distinct; a stable last member may have 0)
    n1_0   -- atoms of member 1 at t=0 (others start at zero)
    branch -- branch[i] = fraction of decays of member i that feed member i+1
    Returns an array of shape (n,) for scalar t, (n, len(t)) for array t.
    """
    lams = [float(x) for x in lams]
    n = len(lams)
    if len(set(lams)) != n:
        raise ValueError("analytic Bateman needs distinct decay constants")
    branch = branch or [1.0] * (n - 1)
    t = np.asarray(t, dtype=float)
    out = []
    for k in range(n):
        prod_l = 1.0
        for i in range(k):
            prod_l *= lams[i] * branch[i]
        s = 0.0
        for i in range(k + 1):
            den = 1.0
            for j in range(k + 1):
                if j != i:
                    den *= lams[j] - lams[i]
            s = s + np.exp(-lams[i] * t) / den
        out.append(n1_0 * prod_l * s)
    return np.array(out)


def bateman_matrix(lams: list[float], n0, t, branch: list[float] | None = None):
    """Same chain solved numerically: N(t) = expm(M t) N(0)."""
    from scipy.linalg import expm
    n = len(lams)
    branch = branch or [1.0] * (n - 1)
    m = np.zeros((n, n))
    for i, li in enumerate(lams):
        m[i, i] = -li
        if i + 1 < n:
            m[i + 1, i] = branch[i] * li
    n0 = np.asarray(n0, dtype=float)
    ts = np.atleast_1d(np.asarray(t, dtype=float))
    res = np.array([expm(m * tt) @ n0 for tt in ts]).T
    return res[:, 0] if np.ndim(t) == 0 else res
