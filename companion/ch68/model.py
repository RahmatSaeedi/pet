r"""Chapter 68 model: pure functions (no I/O, no register reads).  Time in seconds unless a name says a.
Activation growth over K identical cycles, its duty-average approximation, decay, sum of fractions, packing,
point-source kerma behind water, sinking fund, lognormal planning ratios, record survival, Currie limit."""
from __future__ import annotations

import math

import numpy as np

N_A = 6.02214076e23
BARN = 1.0e-24
YEAR = 365.25 * 86400.0
DAY = 86400.0
LN2 = math.log(2.0)


def lam_of(half_life_s: float) -> float:
    return LN2 / half_life_s


def atoms_per_kg(mass_fraction: float, atomic_weight: float, isotopic_fraction: float = 1.0) -> float:
    """Target atoms in one kilogram of a material whose mass fraction of the element is given."""
    return 1000.0 * mass_fraction * isotopic_fraction * N_A / atomic_weight


def rate_per_atom(sigma_b: float, phi: float) -> float:
    """Reaction rate per target atom, 1/s, for a one-group flux phi (n/cm2/s)."""
    return sigma_b * BARN * phi


# --- activation over K cycles --------------------------------------------------------------------
# [start: cycles]
def one_cycle_growth(p: float, lam: float, tc: float) -> float:
    """Atoms made per target atom in one irradiation of length tc:
    p (1 - e^{-lam tc})/lam."""
    return p * (-math.expm1(-lam * tc)) / lam


def cycles_growth(p: float, lam: float, tc: float, toff: float,
                  k: int) -> float:
    """Atoms per target atom at the END of the k-th irradiation (exact
    geometric series): N_k = g (1 - r^k)/(1 - r), g = one-cycle growth,
    r = e^{-lam (tc + toff)}."""
    g = one_cycle_growth(p, lam, tc)
    r = math.exp(-lam * (tc + toff))
    if abs(1.0 - r) < 1e-15:
        return g * k
    return g * (1.0 - r ** k) / (1.0 - r)
# [end: cycles]


def cycles_growth_loop(p: float, lam: float, tc: float, toff: float, k: int) -> float:
    """Same quantity by stepping cycle by cycle (a re-run of cycles_growth with a different loop)."""
    n = 0.0
    for _ in range(k):
        n = n * math.exp(-lam * toff)
        n = n * math.exp(-lam * tc) + one_cycle_growth(p, lam, tc)
    return n


# [start: used]
def cycles_growth_used(p: float, lam: float, tc: float, toff: float,
                       k: int, use: float, burn: float = 0.0) -> float:
    """The same series when the target is used up at the rate `use`
    (1/s at power) and the product is burnt at the rate `burn`:
    N_k = g (r^k - q^k)/(r - q), q = e^{-use tc},
    r = e^{-(lam + burn) tc - lam toff}."""
    lb = lam + burn
    g = p * (math.exp(-use * tc) - math.exp(-lb * tc)) / (lb - use)
    q = math.exp(-use * tc)
    r = math.exp(-lb * tc - lam * toff)
    return g * (r ** k - q ** k) / (r - q)
# [end: used]


def cycles_growth_used_loop(p: float, lam: float, tc: float, toff: float, k: int, use: float, burn: float = 0.0) -> float:
    """cycles_growth_used by stepping cycle by cycle (the same physics in another loop)."""
    n, tgt = 0.0, 1.0
    for _ in range(k):
        n *= math.exp(-lam * toff)
        e, x = math.exp(-(lam + burn) * tc), math.exp(-use * tc)
        n = n * e + tgt * p * (x - e) / (lam + burn - use)
        tgt *= x
    return n


def duty_growth_used(p: float, lam: float, duty: float, t: float, use: float, burn: float = 0.0) -> float:
    """Duty-average form of the same: p d (e^{-use d t} - e^{-(lam + burn d) t})/(lam + burn d - use d)."""
    a, b = use * duty, lam + burn * duty
    return p * duty * (math.exp(-a * t) - math.exp(-b * t)) / (b - a)


def duty_growth(p: float, lam: float, duty: float, t_total: float) -> float:
    """Duty-average approximation: the whole life at the mean rate p*duty, N = p duty (1 - e^{-lam T})/lam."""
    return p * duty * (-math.expm1(-lam * t_total)) / lam


def activity(n_atoms: float, lam: float, t_decay: float = 0.0) -> float:
    return lam * n_atoms * math.exp(-lam * t_decay)


def remaining(lam: float, t: float) -> float:
    return math.exp(-lam * t)


def two_step_ni59(n58: float, p58: float, lam59: float, burn59: float, t: float) -> float:
    """Ni-59 atoms after time t of constant irradiation from n58 target atoms: N' = p n58 - (lam + burn) N
    (Ni-58 depletion neglected, printed as a check in the lesson).  Closed form."""
    a = lam59 + burn59
    return p58 * n58 * (-math.expm1(-a * t)) / a


# --- waste sorting ---------------------------------------------------------------------------------
# [start: sort]
def sum_of_fractions(conc: dict, ref: dict) -> float:
    return sum(conc[k] / ref[k] for k in conc if k in ref)


def waste_class(s: float, decades) -> str:
    """Teaching class from the sum of fractions:
    A below d0, B below d1, C below d2, else D."""
    if s < decades[0]:
        return "A"
    if s < decades[1]:
        return "B"
    if s < decades[2]:
        return "C"
    return "D"


def waste_volume_m3(mass_kg: float, density_g_cm3: float,
                    fill: float) -> float:
    """Container volume: mass / (density x fill); 1 g/cm3 = 1000 kg/m3."""
    return mass_kg / (density_g_cm3 * 1000.0 * fill)


def depth_to_reference(c0: float, c_ref: float, relax_cm: float) -> float:
    """Depth where c0 e^{-x/L} falls to c_ref: L ln(c0/c_ref);
    zero if already below."""
    return 0.0 if c0 <= c_ref else relax_cm * math.log(c0 / c_ref)
# [end: sort]


# --- cutting under water ---------------------------------------------------------------------------
# [start: kerma]
def kerma_behind_water(gamma: float, a_MBq: float, x_m: float,
                       mu_per_cm: float, bfun) -> float:
    """Point source behind a water column of depth x:
    K = Gamma A / x^2 * B(mu x) e^{-mu x}, uGy/h.  Gamma is the free-air
    value (Chapter 32), so 1/x^2 is measured from the source."""
    mux = mu_per_cm * x_m * 100.0
    return gamma * a_MBq / (x_m * x_m) * bfun(mux) * math.exp(-mux)
# [end: kerma]


def depth_for_kerma(target_uGy_h: float, gamma: float, a_MBq: float, mu_per_cm: float, bfun,
                    lo: float = 0.05, hi: float = 60.0) -> float:
    """Smallest depth (m) with kerma <= target, by bisection (kerma falls monotonically with depth here)."""
    f = lambda x: kerma_behind_water(gamma, a_MBq, x, mu_per_cm, bfun) - target_uGy_h
    if f(lo) <= 0:
        return lo
    if f(hi) > 0:
        return float("inf")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --- funding ---------------------------------------------------------------------------------------
def pv_factor(rate: float, years: float) -> float:
    return (1.0 + rate) ** (-years)


# [start: fund]
def sinking_payment(liability: float, rate: float, years: float) -> float:
    """Level yearly payment growing to `liability` in `years`:
    L r/((1+r)^T - 1)."""
    if rate == 0.0:
        return liability / years
    return liability * rate / ((1.0 + rate) ** years - 1.0)


def fund_balance(payment: float, rate: float, years: float) -> float:
    """Value after `years` of level yearly payments: P ((1+r)^n - 1)/r."""
    if rate == 0.0:
        return payment * years
    return payment * ((1.0 + rate) ** years - 1.0) / rate
# [end: fund]


def lognormal_quantile_factor(sigma_ln: float, z: float) -> float:
    """Factor exp(z sigma) of a lognormal quantity at standard-normal quantile z, relative to its median."""
    return math.exp(z * sigma_ln)


def lognormal_mean_factor(sigma_ln: float) -> float:
    return math.exp(0.5 * sigma_ln * sigma_ln)


# --- records ---------------------------------------------------------------------------------------
def log_uniform_sigma(lo: float, hi: float) -> float:
    """Standard deviation of ln x when x is log-uniform on [lo, hi]: ln(hi/lo)/sqrt(12)."""
    return math.log(hi / lo) / math.sqrt(12.0)


def posterior_sigma(sigma_prior: float, sigma_meas: float, n: int) -> float:
    """Normal prior on ln x with spread sigma_prior combined with n independent measurements of spread sigma_meas."""
    return math.sqrt(1.0 / (1.0 / sigma_prior ** 2 + n / sigma_meas ** 2))


def survival(p_loss_per_year: float, years: float) -> float:
    return (1.0 - p_loss_per_year) ** years


def survival_copies(p_survive_one: float, copies: int) -> float:
    """At least one of k INDEPENDENT copies survives (the independence is the assumption)."""
    return 1.0 - (1.0 - p_survive_one) ** copies


# --- final survey ----------------------------------------------------------------------------------
def survey_mean_limit(sd_rel: float, n: int, z: float) -> float:
    """Upper confidence factor of the mean of n samples with relative sd between samples: 1 + z sd/sqrt(n)."""
    return 1.0 + z * sd_rel / math.sqrt(n)


def samples_needed(sd_rel: float, z: float, frac_threshold: float) -> int:
    """Smallest n with the upper confidence limit of the mean at or below the threshold fraction of the
    reference, when the true mean sits at the fraction f: solve f (1 + z sd/sqrt(n)) <= 1 for given f."""
    # f * (1 + z sd / sqrt(n)) <= 1  ->  sqrt(n) >= z sd f / (1 - f)
    if frac_threshold >= 1.0:
        return 10 ** 9
    return max(1, math.ceil((z * sd_rel * frac_threshold / (1.0 - frac_threshold)) ** 2))


def interp_loglog_power_integral(t_points, p_points, t_lo: float, t_hi: float) -> float:
    """Integral of a piecewise power-law P(t) = P_i (t/t_i)^s_i over [t_lo, t_hi] (log-log straight lines
    between the tabulated points, which is exact for each piece)."""
    total = 0.0
    for i in range(len(t_points) - 1):
        a, b = t_points[i], t_points[i + 1]
        lo, hi = max(a, t_lo), min(b, t_hi)
        if hi <= lo:
            continue
        s = math.log(p_points[i + 1] / p_points[i]) / math.log(b / a)
        pa = p_points[i] * (lo / a) ** s
        if abs(s + 1.0) < 1e-12:
            total += pa * lo * math.log(hi / lo)
        else:
            total += pa * lo * ((hi / lo) ** (s + 1.0) - 1.0) / (s + 1.0)
    return total


def trapezoid_integral(t_points, p_points, t_lo: float, t_hi: float, n: int = 20000) -> float:
    """Plain trapezoid on a log-log interpolant, for the comparison with the exact power-law integral."""
    ts = np.linspace(t_lo, t_hi, n)
    lt, lp = np.log(np.asarray(t_points)), np.log(np.asarray(p_points))
    ps = np.exp(np.interp(np.log(ts), lt, lp))
    return float(np.trapezoid(ps, ts) if hasattr(np, "trapezoid") else np.trapz(ps, ts))
