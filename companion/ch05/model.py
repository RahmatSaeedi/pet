"""Chapter 5 model: specific activity, delivery radius, multi-source
availability, weighted MCDA with weight sensitivity, levelized cost.
Pure functions; programs read inputs from the register and print.
"""
from __future__ import annotations

import math
from itertools import product as _product

import numpy as np

NA = 6.02214076e23
LN2 = math.log(2.0)
U_MEV = 931.49410242      # MeV per u (CODATA 2018, as AME2020)


# ---------------------------------------------------------------- activity

def molar_mass(mass_number: int, mass_excess_mev: float) -> float:
    """Atomic molar mass (g/mol) from the mass excess: M = A + Delta/(u c^2)."""
    return mass_number + mass_excess_mev / U_MEV


def max_specific_activity(t_half_s: float, molar_mass_g: float) -> float:
    """Theoretical (carrier-free) specific activity in Bq/g: lambda N_A / M
    (eq-ch05-sa-max)."""
    return LN2 / t_half_s * NA / molar_mass_g


def max_molar_activity(t_half_s: float) -> float:
    """Theoretical molar activity in Bq/mol: lambda N_A."""
    return LN2 / t_half_s * NA


def atoms(activity_bq: float, t_half_s: float) -> float:
    """Number of radioactive atoms for an activity: N = A / lambda."""
    return activity_bq * t_half_s / LN2


# ---------------------------------------------------------------- radius

def max_transport_time(t_half: float, f_max: float, t_process: float,
                       t_wait: float) -> float:
    """Longest transport time (same unit as t_half) for which the whole chain
    EOB -> injection keeps the decay factor within f_max (eq-ch05-radius):
    t_tr = T1/2 log2(F_max) - t_process - t_wait; negative -> impossible."""
    return t_half * math.log2(f_max) - t_process - t_wait


def delivery_radius(t_transport_h: float, speed_kmh: float) -> float:
    return max(0.0, t_transport_h) * speed_kmh


# ---------------------------------------------------------------- reliability

def parallel_availability(avail: list[float]) -> float:
    """Independent sources in parallel: 1 - prod(1 - a_i)
    (eq-ch05-parallel)."""
    u = 1.0
    for a in avail:
        u *= (1.0 - a)
    return 1.0 - u


def identical_with_ccf(a: float, n: int, beta: float) -> float:
    """n identical sources with a beta-factor common-cause share of the
    unavailability (eq-ch05-ccf): U = ((1 - beta) U1)^n + beta U1."""
    u1 = 1.0 - a
    return 1.0 - (((1.0 - beta) * u1) ** n + beta * u1)


def k_of_n(a: float, n: int, k: int) -> float:
    """Probability that at least k of n independent identical sources work."""
    return sum(math.comb(n, j) * a ** j * (1 - a) ** (n - j) for j in range(k, n + 1))


# ---------------------------------------------------------------- MCDA

def benefit_score(x: list[float]) -> list[float]:
    """Ratio scaling of a benefit criterion to 0-10: 10 x / max(x)."""
    m = max(x)
    return [10.0 * v / m for v in x]


def cost_score(x: list[float]) -> list[float]:
    """Ratio scaling of a cost criterion to 0-10: 10 min(x) / x."""
    m = min(x)
    return [10.0 * m / v for v in x]


def weighted_sum(scores: np.ndarray, weights) -> np.ndarray:
    """scores: options x criteria (0-10); weights sum to 1 (eq-ch05-mcda)."""
    w = np.asarray(weights, dtype=float)
    if not math.isclose(w.sum(), 1.0, rel_tol=1e-9):
        raise ValueError("weights must sum to 1")
    return np.asarray(scores, dtype=float) @ w


def reweight(weights, j: int, wj: float) -> np.ndarray:
    """Set weight j to wj and rescale the others in proportion (sum stays 1)."""
    w = np.asarray(weights, dtype=float).copy()
    rest = 1.0 - w[j]
    w = w * (1.0 - wj) / rest if rest > 0 else w
    w[j] = wj
    return w


def crossover_weight(scores, weights, j: int, steps: int = 2001):
    """Smallest and largest weight of criterion j for which the baseline
    winner stays first; None if it never changes in [0, 1]."""
    base = int(np.argmax(weighted_sum(scores, weights)))
    keep = []
    for wj in np.linspace(0.0, 1.0, steps):
        if int(np.argmax(weighted_sum(scores, reweight(weights, j, wj)))) == base:
            keep.append(wj)
    return base, (min(keep), max(keep)) if keep else None


def dirichlet_rank1(scores, weights, concentration: float, n: int, seed: int):
    """Probability that each option ranks first when the weights are drawn
    from a Dirichlet distribution centred on the baseline weights."""
    rng = np.random.default_rng(seed)
    w = rng.dirichlet(np.asarray(weights) * concentration, n)
    tot = np.asarray(scores, dtype=float) @ w.T            # options x n
    winners = np.argmax(tot, axis=0)
    return np.bincount(winners, minlength=len(scores)) / n


# ---------------------------------------------------------------- cost

def crf(rate: float, years: int) -> float:
    """Capital recovery factor r (1+r)^n / ((1+r)^n - 1) (eq-ch05-crf)."""
    if rate == 0:
        return 1.0 / years
    g = (1.0 + rate) ** years
    return rate * g / (g - 1.0)


def levelized_cost(capex: float, fixed: float, variable: float, doses: float,
                   rate: float, years: int) -> float:
    """Cost per dose = (capex CRF + fixed)/doses + variable (eq-ch05-lcod)."""
    return (capex * crf(rate, years) + fixed) / doses + variable


# ---------------------------------------------------------------- AHP

def ahp_matrix_from_upper(m) -> np.ndarray:
    """Exactly reciprocal pairwise matrix from the upper triangle of m."""
    a = np.array(m, dtype=float)
    n = a.shape[0]
    out = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            out[i, j] = a[i, j]
            out[j, i] = 1.0 / a[i, j]
    return out


def ahp_weights(a: np.ndarray):
    """Principal-eigenvector weights, lambda_max, consistency index and the
    consistency ratio CR = CI / RI is computed by the caller (eq-ch05-ahp)."""
    vals, vecs = np.linalg.eig(a)
    k = int(np.argmax(vals.real))
    w = np.abs(vecs[:, k].real)
    w = w / w.sum()
    lam = float(vals[k].real)
    n = a.shape[0]
    ci = (lam - n) / (n - 1)
    return w, lam, ci


# ---------------------------------------------------------------- market

def hhi(shares) -> float:
    """Herfindahl-Hirschman index of market shares given as fractions (0-1)."""
    s = np.asarray(shares, dtype=float)
    return float(np.sum(s ** 2))


def n_minus_1_margin(capacities, demand: float, orc: float) -> float:
    """Capacity left after losing the largest supplier, divided by the demand
    including the outage reserve: (sum - max) / (demand (1 + orc))."""
    c = np.asarray(capacities, dtype=float)
    return float((c.sum() - c.max()) / (demand * (1.0 + orc)))


# ---------------------------------------------------------------- cash flow

def npv(cash, rate: float) -> float:
    """Net present value of cash[t] at the END of year t+1 (t = 0..n-1)."""
    return float(sum(c / (1.0 + rate) ** (t + 1) for t, c in enumerate(cash)))


def levelized_from_flows(capex: float, costs, doses, rate: float) -> float:
    """Levelized cost per dose with year-by-year costs and doses:
    (capex + NPV(costs)) / NPV(doses) (eq-ch05-lcod-flows)."""
    return (capex + npv(costs, rate)) / npv(doses, rate)


def hubs_needed(area_km2: float, radius_km: float, packing: float) -> int:
    """Hubs needed to cover an area with discs of a given radius."""
    if radius_km <= 0:
        raise ValueError("radius must be positive")
    return math.ceil(packing * area_km2 / (math.pi * radius_km ** 2))


def availability_from_mtbf(mtbf: float, mttr: float) -> float:
    """Steady-state availability of a repairable unit: MTBF / (MTBF + MTTR)
    (eq-ch05-mtbf)."""
    return mtbf / (mtbf + mttr)


def beta_posterior(n: int, k_fail: int, a0: float = 1.0, b0: float = 1.0):
    """Beta posterior of a success probability after n trials with k_fail
    failures and a Beta(a0, b0) prior: mean and 5 / 95 % quantiles."""
    from scipy.stats import beta
    a, b = a0 + n - k_fail, b0 + k_fail
    return a / (a + b), float(beta.ppf(0.05, a, b)), float(beta.ppf(0.95, a, b))


# ---------------------------------------------------------------- v4 lessons

def theta_after_eob(theta0: float, t: float, t_half: float) -> float:
    """Atom fraction of the radionuclide among all atoms of its element a time
    t after EOB, when the decay product is another element and the stable
    carrier stays (eq-ch05-theta-t)."""
    f = math.exp(-LN2 * t / t_half)
    return theta0 * f / (theta0 * f + (1.0 - theta0))


def occupancy(conc_m: float, kd_m: float) -> float:
    """Equilibrium fraction of receptors bound by a ligand at free
    concentration conc_m (mol/L) with dissociation constant kd_m
    (eq-ch05-occupancy): c / (c + K_D)."""
    return conc_m / (conc_m + kd_m)


def mass_limit_ug(kd_m: float, volume_l: float, occ_max: float,
                  molar_mass_g: float) -> float:
    """Largest ligand mass (ug) that keeps the equilibrium occupancy at or
    below occ_max in a volume volume_l (eq-ch05-mass-limit)."""
    c = kd_m * occ_max / (1.0 - occ_max)
    return c * volume_l * molar_mass_g * 1e6


def series_availability(avail: list[float]) -> float:
    """Every element needed (series): product of availabilities
    (eq-ch05-series)."""
    p = 1.0
    for a in avail:
        p *= a
    return p


def interval_score(x: list[float], worst: float, best: float) -> list[float]:
    """Interval (linear value function) score on 0-10 between two reference
    levels: 10 (x - worst) / (best - worst) (eq-ch05-interval)."""
    return [10.0 * (v - worst) / (best - worst) + 0.0 for v in x]


def total_vs_weight(scores, weights, j: int, wj: float) -> np.ndarray:
    """Weighted totals when weight j is set to wj and the others are rescaled
    in proportion (eq-ch05-vw)."""
    return weighted_sum(scores, reweight(weights, j, wj))


def crossover_analytic(scores, weights, j: int, a: int, b: int):
    """Weight of criterion j at which options a and b tie, the other weights
    rescaled in proportion (eq-ch05-crossover). None if parallel."""
    s = np.asarray(scores, dtype=float)
    w = np.asarray(weights, dtype=float)
    d = s[a] - s[b]                       # score differences per criterion
    rest = 1.0 - w[j]
    others = float(np.dot(np.delete(w, j), np.delete(d, j)) / rest)
    den = d[j] - others
    if abs(den) < 1e-15:
        return None
    return -others / den


def dirichlet_moments(weights, concentration: float):
    """Mean and standard deviation of each weight of a Dirichlet distribution
    with parameters c w_j (quoted property; checked by sampling)."""
    w = np.asarray(weights, dtype=float)
    return w, np.sqrt(w * (1.0 - w) / (concentration + 1.0))


def present_value(amount: float, rate: float, years: float) -> float:
    """Present value of an amount paid after a number of years
    (eq-ch05-pv)."""
    return amount / (1.0 + rate) ** years


def annuity_factor(rate: float, years: int) -> float:
    """Present value of 1 per year at the end of years 1..n (eq-ch05-annuity):
    (1 - (1+r)^-n) / r."""
    if rate == 0:
        return float(years)
    return (1.0 - (1.0 + rate) ** -years) / rate


def binomial_pmf(n: int, j: int, a: float) -> float:
    """Probability that exactly j of n independent sources work."""
    return math.comb(n, j) * a ** j * (1 - a) ** (n - j)


def power_iteration(a, steps: int):
    """Principal eigenvector by repeated multiplication (eq-ch05-ahp):
    x <- A x / sum(A x), starting from equal weights. Returns the vector
    after each step and the eigenvalue estimate sum(A x) / sum(x)."""
    a = np.asarray(a, dtype=float)
    x = np.full(a.shape[0], 1.0 / a.shape[0])
    out = []
    for _ in range(steps):
        y = a @ x
        mu = float(y.sum() / x.sum())
        x = y / y.sum()
        out.append((x.copy(), mu))
    return out
