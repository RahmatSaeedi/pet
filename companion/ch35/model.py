"""Chapter 35 model: pure functions for dose quantities, source-to-person
dose, MIRD cumulated activity, ALARA optimisation and monitoring statistics.

Nothing here reads a file: inputs are arguments, so the tests can call every
function with numbers that are known by hand. Units are stated per function.
Dose conversion: an air kerma in Gy is read as Sv by the caller (convention
A-680, open item U-345); no function applies a conversion by itself.
"""
from __future__ import annotations

import math

MEV_J = 1.602176634e-13      # J per MeV (exact: e x 1e6 x ...)
LN2 = math.log(2.0)


# ------------------------------------------------------------------ kerma
def loglog(x: float, x1: float, x2: float, y1: float, y2: float) -> float:
    """Log-log interpolation of a smooth tabulated coefficient."""
    t = (math.log(x) - math.log(x1)) / (math.log(x2) - math.log(x1))
    return math.exp(math.log(y1) + t * (math.log(y2) - math.log(y1)))


def air_kerma_rate_constant(photons_per_decay: float, e_mev: float,
                            mu_en_rho_cm2_g: float) -> float:
    """Air-kerma-rate constant of an unattenuated point source, in
    microGy m^2 / (MBq h), for photons of one energy.

    kerma rate = (A y / 4 pi r^2) * E * (mu_en/rho)   per unit activity A.
    1 cm^2/g = 0.1 m^2/kg;  1 MBq = 1e6 /s;  1 h = 3600 s;  1 Gy = 1e6 microGy.
    """
    per_bq_m2_per_s = photons_per_decay / (4.0 * math.pi)       # at r = 1 m
    energy_j = e_mev * MEV_J
    mu_m2_kg = mu_en_rho_cm2_g * 0.1
    gy_per_s_per_bq = per_bq_m2_per_s * energy_j * mu_m2_kg
    return gy_per_s_per_bq * 1e6 * 3600.0 * 1e6                 # uGy m2/(MBq h)


def point_rate(gamma: float, a_mbq: float, r_m: float) -> float:
    """Dose rate (microGy/h) at distance r from a point source (inverse square)."""
    return gamma * a_mbq / (r_m * r_m)


def line_rate(gamma: float, a_mbq: float, length_m: float, d_m: float) -> float:
    """Dose rate (microGy/h) at perpendicular distance d from the middle of a
    uniform line source of the given length (no attenuation, no build-up):
    Gamma A / (L d) * 2 arctan(L / 2d)."""
    theta = 2.0 * math.atan(length_m / (2.0 * d_m))
    return gamma * a_mbq / (length_m * d_m) * theta


# ----------------------------------------------------- protection quantities
def equivalent_dose(w_r: float, d_gy: float) -> float:
    return w_r * d_gy


def effective_dose(w_t: dict, h_t: dict) -> float:
    """E = sum over tissues w_T H_T; tissues missing from h_t count as 0.
    The caller chooses the unit of h_t (the result has the same unit)."""
    return sum(w * h_t.get(t, 0.0) for t, w in w_t.items())


def uniform_effective_dose(w_t: dict, h: float) -> float:
    """Every tissue receives the same equivalent dose h: E = h * sum w_T."""
    return effective_dose(w_t, {t: h for t in w_t})


def sum_weights(w_t: dict) -> float:
    return sum(w_t.values())


# --------------------------------------------------- dose from a decaying source
def tau_h(t_half_h: float) -> float:
    return t_half_h / LN2


def decay_factor(t_half_h: float, t_h: float) -> float:
    return math.exp(-t_h / tau_h(t_half_h))


def integrated_dose(gamma: float, a0_mbq: float, t_half_h: float, r_m: float,
                    t1_h: float, t2_h: float | None) -> float:
    """Dose (microGy) at distance r from a point source of activity a0 at
    time 0 that decays with the given half-life, accumulated from t1 to t2
    (t2 = None: to infinity):  Gamma a0 tau (e^{-t1/tau} - e^{-t2/tau}) / r^2."""
    tau = tau_h(t_half_h)
    upper = 0.0 if t2_h is None else math.exp(-t2_h / tau)
    return gamma * a0_mbq * tau * (math.exp(-t1_h / tau) - upper) / (r_m * r_m)


# ------------------------------------------------------- internal dosimetry
def cumulated_physical(a0: float, t_half_s: float) -> float:
    """Integral of A0 exp(-lambda t) dt from 0 to infinity (decays): A0 tau."""
    return a0 * t_half_s / LN2


def mean_whole_body_dose(a0_bq: float, t_half_s: float, e_mev_per_decay: float,
                         mass_kg: float) -> float:
    """Uniform whole-body absorbed dose (Gy), physical decay only."""
    return cumulated_physical(a0_bq, t_half_s) * e_mev_per_decay * MEV_J / mass_kg


def bladder_cycle(f: float, a0: float, k: float, lam: float,
                  ts: float, te: float) -> float:
    """Cumulated bladder-content activity (Bq * time unit of k and lam) over a
    filling cycle that starts empty at ts and ends (voiding) at te.

    Body pool excreting fraction f of a0 with biological rate k and physical
    rate lam; bladder: dBl/dt = f k a0 e^{-(lam+k)t} - lam Bl, Bl(ts) = 0, so
    Bl(t) = f a0 e^{-lam t} (e^{-k ts} - e^{-k t})."""
    first = math.exp(-k * ts) * (math.exp(-lam * ts) - math.exp(-lam * te)) / lam
    second = (math.exp(-(lam + k) * ts) - math.exp(-(lam + k) * te)) / (lam + k)
    return f * a0 * (first - second)


def bladder_cumulated(f: float, k: float, lam: float, voids: list[float],
                      horizon: float) -> float:
    """Total cumulated bladder activity per unit injected activity for voiding
    at the times in `voids` (same time unit as k and lam), up to `horizon`.
    The pool is emptied by every void; filling restarts at zero."""
    total = 0.0
    ts = 0.0
    for te in list(voids) + [horizon]:
        if te > horizon:
            te = horizon
        if te > ts:
            total += bladder_cycle(f, 1.0, k, lam, ts, te)
        ts = te
        if ts >= horizon:
            break
    return total


def committed_fraction(t_eff_days: float, years: float) -> float:
    """Fraction of the infinite-time integral of an exponentially retained
    intake that falls inside the first `years` years."""
    return 1.0 - math.exp(-LN2 * years * 365.25 / t_eff_days)


def intake_from_air(c_bq_m3: float, breathing_m3_h: float, t_h: float) -> float:
    return c_bq_m3 * breathing_m3_h * t_h


# --------------------------------------------------------------------- ALARA
def crf(rate: float, years: float) -> float:
    """Capital recovery factor: annual payment per unit capital."""
    return rate / (1.0 - (1.0 + rate) ** (-years))


def total_cost(annual_protection: float, alpha_per_person_sv: float,
               s_person_sv: float) -> float:
    return annual_protection + alpha_per_person_sv * s_person_sv


def optimum_thickness(alpha: float, s0: float, mu: float, c: float) -> float:
    """Minimiser of c t + alpha s0 exp(-mu t) over t >= 0 (0 if the slope is
    already positive at t = 0): t* = ln(alpha s0 mu / c) / mu."""
    arg = alpha * s0 * mu / c
    return max(0.0, math.log(arg) / mu) if arg > 1.0 else 0.0


def break_even_alpha(delta_cost: float, delta_s: float) -> float:
    """Value of alpha at which an extra protection cost equals the dose cost it
    averts: alpha* = delta_cost / delta_s (delta_s = collective dose averted)."""
    return delta_cost / delta_s


# ---------------------------------------------------------------- statistics
def norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def lognormal_exceed(median: float, gsd: float, x: float) -> float:
    """P(X > x) for a lognormal variable with the given median and
    geometric standard deviation."""
    z = (math.log(x) - math.log(median)) / math.log(gsd)
    return 1.0 - norm_cdf(z)


def lognormal_mean(median: float, gsd: float) -> float:
    s = math.log(gsd)
    return median * math.exp(0.5 * s * s)


def any_exceeds(p: float, n: int) -> float:
    return 1.0 - (1.0 - p) ** n


def critical_level(sigma_net: float, z: float = 1.645) -> float:
    """Decision level (Gaussian, known sigma, one-sided): L_C = z sigma_net."""
    return z * sigma_net


def detection_limit(sigma_net: float, z: float = 1.645) -> float:
    """L_D = L_C + z sigma_net (same error rates, known sigma)."""
    return 2.0 * z * sigma_net


def detect_probability(true_dose: float, sigma_net: float, z: float = 1.645) -> float:
    """Probability that the net reading exceeds the decision level."""
    return 1.0 - norm_cdf((z * sigma_net - true_dose) / sigma_net)
