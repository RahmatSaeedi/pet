"""Chapter 1 model: demand, capacity, batch activity, overfill (pure functions).

Everything here is a pure function of its arguments; the worked-example
programs (we*.py) read the inputs from data/homayoun-register.yml and print.
Times inside one call share one unit (minutes unless the name says otherwise).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

# ---------------------------------------------------------------- demand

@dataclass(frozen=True)
class Indication:
    name: str
    incidence_per_1e5: float      # I_k, new cases per 1e5 per year
    pet_fraction: float           # f_k
    scans_per_patient: float      # n_k


def epi_scans(population: float, ind: list[Indication]) -> list[tuple[str, float]]:
    """Annual scans per indication: P/1e5 * I_k * f_k * n_k  (eq-ch01-epi)."""
    return [(i.name, population / 1e5 * i.incidence_per_1e5 * i.pet_fraction
             * i.scans_per_patient) for i in ind]


def capacity_per_day(n_scanners: int, day_hours: float, availability: float,
                     slot_min: float) -> float:
    """Patients per day a scanner fleet can serve (eq-ch01-cap-scanner)."""
    if slot_min <= 0:
        raise ValueError("slot must be positive")
    return n_scanners * math.floor(day_hours * 60.0 * availability / slot_min)


def logistic(t, n0: float, n_inf: float, r: float):
    """Logistic adoption curve N(t) (eq-ch01-logistic); t in years from start."""
    t = np.asarray(t, dtype=float)
    return n_inf / (1.0 + (n_inf / n0 - 1.0) * np.exp(-r * t))


def tri_sample(a: float, c: float, b: float, u):
    """Inverse-CDF sample of the triangular distribution
    (eq-ch01-tri-sample)."""
    if not a <= c <= b or a == b:
        raise ValueError("need a <= c <= b and a < b")
    u = np.asarray(u, dtype=float)
    # [start: tri]
    fc = (c - a) / (b - a)
    left = a + np.sqrt(u * (b - a) * (c - a))
    right = b - np.sqrt((1.0 - u) * (b - a) * (b - c))
    return np.where(u < fc, left, right)
    # [end: tri]


def tri_mean(a: float, c: float, b: float) -> float:
    return (a + b + c) / 3.0


# ---------------------------------------------------------------- batches

def batch_need(inj_times, a_inj, t_eos: float, t_half: float,
               eta_post: float = 1.0) -> float:
    """Activity needed at EOS for injections at inj_times (eq-ch01-batch-sum).

    inj_times and t_eos in the same unit as t_half; a_inj scalar or per patient.
    """
    lam = math.log(2.0) / t_half
    t = np.asarray(inj_times, dtype=float)
    a = np.broadcast_to(np.asarray(a_inj, dtype=float), t.shape)
    if np.any(t < t_eos):
        raise ValueError("an injection is scheduled before the end of synthesis")
    return float(np.sum(a * np.exp(lam * (t - t_eos))) / eta_post)


def batch_need_geometric(n: int, t1: float, delta: float, a_inj: float,
                         t_eos: float, t_half: float,
                         eta_post: float = 1.0) -> float:
    """Closed form for n equally spaced injections
    (eq-ch01-batch-geometric)."""
    lam = math.log(2.0) / t_half
    q = math.exp(lam * delta)
    series = n if delta == 0 else (q ** n - 1.0) / (q - 1.0)
    return a_inj / eta_post * math.exp(lam * (t1 - t_eos)) * series


def schedule(start: float, n: int, delta: float) -> list[float]:
    """n equally spaced injection times from start."""
    return [start + k * delta for k in range(n)]


# ---------------------------------------------------------------- destinations

def overfill_factor(t_transport: float, t_half: float) -> float:
    """F_over = exp(lambda t_tr) for loss-free transport (eq-ch01-overfill)."""
    return math.exp(math.log(2.0) / t_half * t_transport)


def dispatch_split(needs: list[float], transports: list[float], t_half: float):
    """Activity to allocate at dispatch per destination (eq-ch01-overfill-sum).

    Returns (allocations, total, share_of_activity, share_of_need).
    """
    alloc = [n * overfill_factor(t, t_half) for n, t in zip(needs, transports)]
    total = sum(alloc)
    return alloc, total, [a / total for a in alloc], [n / sum(needs) for n in needs]


# ---------------------------------------------------------------- yields

def to_decay_corrected(eta_ndc: float, t_synth: float, t_half: float) -> float:
    """eta_dc = eta_ndc * exp(lambda t_s)  (eq-ch01-yield-dc)."""
    return eta_ndc * math.exp(math.log(2.0) / t_half * t_synth)


def to_non_decay_corrected(eta_dc: float, t_synth: float, t_half: float) -> float:
    return eta_dc * math.exp(-math.log(2.0) / t_half * t_synth)


def equivalent_minutes(eta: float, t_half_min: float) -> float:
    """Minutes of delay with the same effect as 1 percentage point of yield
    eta (eq-ch01-equivalent-minutes): 0.01 / (lambda * eta)."""
    return 0.01 / (math.log(2.0) / t_half_min * eta)


# ---------------------------------------------------------------- constraints

def binding_constraint(capacities: dict[str, float]) -> tuple[str, float]:
    """Name and value of the smallest capacity (patients/day)."""
    name = min(capacities, key=capacities.get)
    return name, capacities[name]


def little(arrival_rate: float, time_in_system: float) -> float:
    """Little's law L = lambda W (eq-ch01-little)."""
    return arrival_rate * time_in_system


# ---------------------------------------------------------------- daily peak

def poisson_day(mean: float, capacity: int):
    """Daily referrals K ~ Poisson(mean): P(K > capacity), expected excess
    per day E[max(K - C, 0)], and the 90th / 95th percentiles of K."""
    from scipy.stats import poisson
    p_over = float(poisson.sf(capacity, mean))
    k = np.arange(capacity + 1, int(mean + 20 * math.sqrt(mean) + 50))
    excess = float(np.sum((k - capacity) * poisson.pmf(k, mean)))
    p90, p95 = int(poisson.ppf(0.90, mean)), int(poisson.ppf(0.95, mean))
    return p_over, excess, p90, p95


# ---------------------------------------------------------------- queueing

def kingman_wait(rho: float, ca2: float, cs2: float, service: float) -> float:
    """Kingman's approximation of the mean wait in queue of a single server
    (eq-ch01-kingman): W_q = rho/(1-rho) * (ca2 + cs2)/2 * service."""
    if not 0.0 <= rho < 1.0:
        raise ValueError("utilization must be in [0, 1)")
    return rho / (1.0 - rho) * (ca2 + cs2) / 2.0 * service
