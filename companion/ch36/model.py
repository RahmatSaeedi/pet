"""Chapter 36 model: pure functions for the safety-principles chapter.

Nothing is read here. Every input arrives as an argument; common.py reads
the data and the other chapters' results by name. Units: SI unless a name
says otherwise (activity Bq, power W, energy J, time s, kerma Gy).

Sections: hazard and inventory, bare-source kerma, grading ratios,
barriers, classification rule, single-failure logic, reliability (the
Chapter 5 functions are loaded by common.py), standby unavailability.
"""
from __future__ import annotations

import math

import numpy as np

MEV_J = 1.602176634e-13       # J per MeV (exact SI definition)


# ---------------------------------------------------------------- risk
def risk(freq_per_a: float, consequence: float) -> float:
    """Expected consequence per year: f x C (the textbook definition)."""
    return freq_per_a * consequence


def iso_risk_frequency(risk_level: float, consequence: float) -> float:
    """Frequency at which a consequence C has expected value risk_level:
    the equal-risk line f = R / C (slope -1 on log-log axes)."""
    return risk_level / consequence


# ------------------------------------------------------------ inventory
def saturation_activity(F: float, y: float, lam: float, T: float) -> float:
    """Activity (Bq) of a nuclide fed directly at rate F*y (1/s) and lost by
    decay only, after irradiation time T: F y (1 - exp(-lam T)).  F fission
    rate 1/s, y cumulative yield per fission, lam 1/s, T s.  The chain delay
    of the precursors and the burn-out of the nuclide are not modelled."""
    return F * y * (1.0 - math.exp(-lam * T))


def saturation_fraction(lam: float, T: float) -> float:
    return 1.0 - math.exp(-lam * T)


def decay_power(P0: float, ratio: float) -> float:
    return P0 * ratio


def stored_energy(C_J_per_K: float, dT_K: float) -> float:
    """Lumped sensible heat C dT (J)."""
    return C_J_per_K * dT_K


def seconds_of_power(E_J: float, P_W: float) -> float:
    """How many seconds of full power an energy E equals: E / P."""
    return E_J / P_W


# ------------------------------------------------------ bare-source kerma
def mean_photon_energy_J(power_W: float, photons_per_s: float) -> float:
    return power_W / photons_per_s


def bare_kerma_rate(photons_per_s: float, E_J: float, mu_en_rho_cm2_g: float,
                    r_m: float) -> float:
    """Air kerma rate (Gy/s) of a point source with no attenuation:
    S/(4 pi r^2) x E x (mu_en/rho)."""
    mu_m2_kg = mu_en_rho_cm2_g * 0.1        # 1 cm2/g = 0.1 m2/kg
    fluence_rate = photons_per_s / (4.0 * math.pi * r_m ** 2)
    return fluence_rate * E_J * mu_m2_kg


def water_transmission(mu_per_cm: float, depth_cm: float) -> float:
    """Uncollided transmission exp(-mu x); build-up not included, so it is a
    lower bound of the transmitted dose (stated wherever it is used)."""
    return math.exp(-mu_per_cm * depth_cm)


# ------------------------------------------------------------- barriers
def retention_product(factors) -> float:
    """Fraction escaping a chain of independent barriers: product of the
    per-barrier escape fractions."""
    p = 1.0
    for f in factors:
        p *= f
    return p


def levels_failure(p_levels, beta_org: float = 0.0, p_org: float = 0.0):
    """Probability that every level fails: independent product, with a
    common organisational term.  P = (1-beta) prod(p_i) + beta p_org with
    beta the share of the failure that is common to all levels."""
    prod = 1.0
    for p in p_levels:
        prod *= p
    return (1.0 - beta_org) * prod + beta_org * p_org


# ------------------------------------------------------ classification
CONSEQ = {"high": 3, "medium": 2, "low": 1, "none": 0}


def classify(performs_safety_function: bool, conseq_of_failure: str,
             redundant_cover: bool) -> int:
    """Teaching classification rule (NOT a published method).
    Returns 1 (highest), 2, 3 or 0 (not classified).
    1: performs a safety function and failure has high consequence with no
       redundant cover; 2: performs a safety function, or high consequence
       with cover; 3: medium consequence; 0: low or none."""
    c = CONSEQ[conseq_of_failure]
    if performs_safety_function and c == 3 and not redundant_cover:
        return 1
    if performs_safety_function or c == 3:
        return 2
    if c == 2:
        return 3
    return 0


# ------------------------------------------------------- single failure
def survives_single_failure(n: int, need: int) -> bool:
    """A group of n identical trains with need required: the function
    survives the loss of any one train if n - 1 >= need."""
    return n - 1 >= need


def worst_single_failure_remaining(worths) -> float:
    """Total worth left when the single most valuable member fails.
    (Additive worths: interaction between members is NOT included.)"""
    w = sorted(worths)
    return float(sum(w) - w[-1])


# --------------------------------------------------------- reliability
def one_oo_two_unavail(u1: float, beta: float) -> float:
    """1-out-of-2: function fails if both fail.  Chapter 5's form
    U = ((1-beta) U1)^2 + beta U1 with U1 = single-train unavailability."""
    return ((1.0 - beta) * u1) ** 2 + beta * u1


def two_oo_three_unavail(u1: float, beta: float) -> float:
    """2-out-of-3 for the SAME function: fails if at least 2 of 3 fail.
    Independent part: 3 q^2 (1-q) + q^3 with q=(1-beta)U1; common part beta U1."""
    q = (1.0 - beta) * u1
    return 3 * q * q * (1 - q) + q ** 3 + beta * u1


def standby_unavail_exact(lam: float, T: float) -> float:
    """Mean unavailability of a standby item with undetected failure rate
    lam tested every T and restored as new: 1 - (1 - e^{-lam T})/(lam T).
    Written as 1 + expm1(-lam T)/(lam T), which is the same quantity without
    the catastrophic cancellation of the naive form for lam T below ~1e-6
    (the naive form returns a NEGATIVE unavailability at lam T = 1e-8)."""
    x = lam * T
    return 1.0 + math.expm1(-x) / x


def standby_unavail_approx(lam: float, T: float) -> float:
    """First-order: lam T / 2."""
    return lam * T / 2.0


# ---------------------------------------------------------- margins
def margin_ratio(limit_value: float, calc_value: float) -> float:
    """limit / calculated (>1 when the calculation is below the limit)."""
    return limit_value / calc_value


def factor_chain(*factors) -> float:
    return float(np.prod(factors))


# --------------------------------------------------- water shielding (own)
def loglog_interp(x, x1, x2, y1, y2):
    """Interpolate y between (x1, y1) and (x2, y2) linearly in ln x, ln y."""
    t = (math.log(x) - math.log(x1)) / (math.log(x2) - math.log(x1))
    return math.exp(math.log(y1) + t * (math.log(y2) - math.log(y1)))


def interp_lnB(mfp: float, mfps, Bs) -> float:
    """Buildup factor at mfp by linear interpolation of ln B in mfp."""
    return float(math.exp(np.interp(mfp, mfps, np.log(Bs))))


def shielded_fraction(mu_per_cm: float, depth_cm: float, mfps, Bs) -> float:
    """Dose fraction behind a water layer: B(mu x) exp(-mu x); at depth 0 it
    is 1 by definition (B(0) = 1)."""
    if depth_cm <= 0.0:
        return 1.0
    x = mu_per_cm * depth_cm
    B = interp_lnB(x, [0.0] + list(mfps), [1.0] + list(Bs))
    return B * math.exp(-x)
