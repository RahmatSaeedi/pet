"""Chapter 53 model: voting reliability, setpoint arithmetic, software evidence,
data-system and governance checks. Pure functions; every input is an argument.

Nothing here is a reliability target, a limit or a setpoint of any facility.
Conventions used throughout the chapter:

  koon(k, n): a TRIP needs at least k of the n channels to signal.
  A demand is MISSED when fewer than k channels signal, i.e. when at least
  n-k+1 channels have failed dangerous. A trip is SPURIOUS when at least k
  channels signal without a demand.
"""
from __future__ import annotations

import hashlib
import itertools
import math

import numpy as np


# --------------------------------------------------------------- probability
def binom_tail(q: float, n: int, j_min: int) -> float:
    """P(at least j_min of n independent units failed), unit failure q."""
    return sum(math.comb(n, j) * q ** j * (1 - q) ** (n - j)
               for j in range(j_min, n + 1))


def missed_trip(q: float, n: int, k: int) -> float:
    """koon missed-trip probability, independent channels."""
    return binom_tail(q, n, n - k + 1)


def missed_trip_beta(q: float, n: int, k: int, beta: float) -> float:
    """Beta-factor form of Chapter 5 and Chapter 38: independent part on
    (1 - beta) q, plus the common part beta q (rare-event, additive)."""
    return missed_trip((1 - beta) * q, n, k) + beta * q


def channel_unavailability(lam_du: float, lam_dd: float, t_proof: float,
                           mttr: float) -> float:
    """Mean probability a channel cannot trip: hidden failure for half a
    proof-test interval on average, plus time under repair after a detected
    failure."""
    return lam_du * t_proof / 2.0 + lam_dd * mttr


def q_of_t(lam: float, t):
    return -np.expm1(-lam * np.asarray(t, dtype=float))


def mean_missed_trip_periodic(lam: float, T: float, n: int, k: int,
                              m: int = 20001) -> float:
    """Exact time average over one proof-test interval of the koon missed-trip
    probability for independent channels with hidden failures q(t) = 1 -
    exp(-lam t); trapezoid on m points (smooth integrand)."""
    t = np.linspace(0.0, T, m)
    q = q_of_t(lam, t)
    j0 = n - k + 1
    f = np.zeros_like(q)
    for j in range(j0, n + 1):
        f += math.comb(n, j) * q ** j * (1 - q) ** (n - j)
    return float(np.trapezoid(f, t) / T)


def sample_missed_trip_periodic(lam: float, T: float, n: int, k: int,
                                n_hist: int, rng) -> tuple[float, float]:
    """Monte Carlo of the same quantity: draw channel failure times, find the
    time after which fewer than k channels can still signal, and average the
    failed fraction of the interval. Returns (mean, standard error)."""
    x = rng.exponential(1.0 / lam, size=(n_hist, n))
    x.sort(axis=1)
    t_fail = x[:, n - k]              # the (n-k+1)-th failure time
    frac = np.clip(T - t_fail, 0.0, None) / T
    return float(frac.mean()), float(frac.std(ddof=1) / math.sqrt(n_hist))


def tripped_fraction(lam_s: float, mttr: float) -> float:
    """Exact stationary probability that one channel sits in the spuriously
    tripped state: alternating exponential up (rate lam_s) and repair (mean
    mttr) periods."""
    return lam_s * mttr / (1.0 + lam_s * mttr)


def spurious_rate(lam_s: float, mttr: float, n: int, k: int) -> float:
    """Rate (per hour) at which the voted system enters the tripped state
    because k channels are tripped, independent spurious signals: a working
    channel trips (rate lam_s) while exactly k-1 of the other n-1 are tripped
    and the rest are working; the tripping channel was itself working, which
    supplies the last factor (1-p). Exact for independent two-state channels."""
    p = tripped_fraction(lam_s, mttr)
    return n * lam_s * math.comb(n - 1, k - 1) * p ** (k - 1) * (1 - p) ** (n - k + 1)


def spurious_rate_approx(lam_s: float, mttr: float, n: int, k: int) -> float:
    """Leading order: p ~ lam_s mttr and (1-p) ~ 1."""
    return n * lam_s * math.comb(n - 1, k - 1) * (lam_s * mttr) ** (k - 1)


def spurious_rate_beta(lam_s: float, mttr: float, n: int, k: int, beta: float) -> float:
    """Independent part on (1 - beta) lam_s plus the common part beta lam_s,
    the same split as missed_trip_beta. A single channel keeps lam_s."""
    if n == 1:
        return spurious_rate(lam_s, mttr, 1, 1)
    return spurious_rate((1 - beta) * lam_s, mttr, n, k) + beta * lam_s


def simulate_spurious(lam_s: float, mttr: float, n: int, k: int, t_end: float,
                      rng, n_rep: int):
    """Event-driven simulation of n independent channels (exponential time to
    spurious trip, exponential repair). Counts entries into the state
    'at least k tripped'. Returns (rate, standard error over replications)."""
    rates = []
    for _ in range(n_rep):
        t = 0.0
        state = np.zeros(n, dtype=bool)          # True = tripped
        count = 0
        # exponential competition: per-channel hazards
        while True:
            haz = np.where(state, 1.0 / mttr, lam_s)
            tot = haz.sum()
            t += rng.exponential(1.0 / tot)
            if t > t_end:
                break
            i = rng.choice(n, p=haz / tot)
            was = state.sum() >= k
            state[i] = not state[i]
            if (not was) and state.sum() >= k:
                count += 1
        rates.append(count / t_end)
    r = np.array(rates)
    return float(r.mean()), float(r.std(ddof=1) / math.sqrt(n_rep))


def t_opt_single(lam_du: float, t_test: float) -> float:
    """Minimum of lam T/2 + t_test/T (1oo1)."""
    return math.sqrt(2.0 * t_test / lam_du)


# --------------------------------------------------------------- control loop
def loop_critical_gain(d: int) -> float:
    """x[k+1] = x[k] - g x[k-d] is stable for 0 < g < 2 sin(pi / (2 (2 d + 1)))."""
    return 2.0 * math.sin(math.pi / (2.0 * (2 * d + 1)))


def loop_spectral_radius(g: float, d: int) -> float:
    """Largest root modulus of z^(d+1) - z^d + g = 0 (the characteristic
    polynomial of the delayed loop), from the companion matrix."""
    c = np.zeros(d + 2)
    c[0] = 1.0
    c[1] += -1.0
    c[-1] += g
    return float(np.max(np.abs(np.roots(c))))


def loop_run(g: float, d: int, n: int, x0: float = 1.0) -> np.ndarray:
    x = np.zeros(n + d + 1)
    x[: d + 1] = x0
    for k in range(d, n + d):
        x[k + 1] = x[k] - g * x[k - d]
    return x[d:]


# --------------------------------------------------------------- single failure
def vote(flags, k: int) -> bool:
    return sum(bool(f) for f in flags) >= k


# --------------------------------------------------------------- setpoints
def srss(values) -> float:
    return math.sqrt(sum(v * v for v in values))


def q_normal(z: float) -> float:
    """Upper tail of the standard normal, P(Z > z)."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def drift_allowance(d_ref: float, t_ref: float, t: float) -> float:
    """Random-walk model: the 2-sigma drift grows as sqrt(interval)."""
    return d_ref * math.sqrt(t / t_ref)


# --------------------------------------------------------------- software
def failure_free_demands(p: float, conf: float) -> int:
    """Smallest n with (1-p)^n <= 1 - conf."""
    return math.ceil(math.log(1.0 - conf) / math.log(1.0 - p))


def failure_free_hours(lam: float, conf: float) -> float:
    return -math.log(1.0 - conf) / lam


def eckhardt_lee(mass_hard: float, th_hard: float, th_easy: float):
    """Toy difficulty function: a fraction `mass_hard` of the demand profile
    is hard (version failure probability th_hard), the rest easy. Returns
    (mean single-version pfd, joint pfd of two independently built versions,
    joint pfd if failures were independent)."""
    mean = mass_hard * th_hard + (1 - mass_hard) * th_easy
    joint = mass_hard * th_hard ** 2 + (1 - mass_hard) * th_easy ** 2
    return mean, joint, mean ** 2


# --------------------------------------------------------------- data systems
def decay_correction_error(t_half_s: float, dt_s: float) -> float:
    """Relative error of a decay-corrected activity when the clock is wrong
    by dt: 1 - exp(-ln2 dt / T)."""
    return -math.expm1(-math.log(2.0) * dt_s / t_half_s)


def chain_hash(records: list[str]) -> list[str]:
    """Hash chain: h_i = SHA-256(h_{i-1} || record_i). Detects any later
    alteration of an earlier record (integrity of a log, nothing more)."""
    out, prev = [], ""
    for r in records:
        prev = hashlib.sha256((prev + "|" + r).encode("utf-8")).hexdigest()
        out.append(prev)
    return out


def trace_forward(edges: dict, start: str) -> set:
    """All nodes reachable from start along 'is input to' edges."""
    seen, stack = set(), [start]
    while stack:
        u = stack.pop()
        for v in edges.get(u, ()):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def invert(edges: dict) -> dict:
    inv: dict = {}
    for u, vs in edges.items():
        for v in vs:
            inv.setdefault(v, []).append(u)
    return inv


def audit_sample_size(defect_rate: float, conf: float) -> int:
    """Zero-acceptance attribute sampling: smallest n with
    (1-p)^n <= 1 - conf (the same formula as failure-free demands)."""
    return failure_free_demands(defect_rate, conf)


def raci_problems(matrix: dict) -> list[str]:
    """Rows are activities, values dicts role->letters. A valid row has exactly
    one A and at least one R."""
    bad = []
    for act, row in matrix.items():
        a = sum(1 for v in row.values() if "A" in v)
        r = sum(1 for v in row.values() if "R" in v)
        if a != 1:
            bad.append(f"{act}: {a} accountable")
        if r < 1:
            bad.append(f"{act}: no responsible role")
    return bad
