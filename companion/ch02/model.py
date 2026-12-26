"""Chapter 2 model: PET imaging physics for tracer supply (pure functions).

Every function here is a pure function of its arguments; the programs
(we*.py and the lesson programs) read the inputs from data/*.yml and print.
Units are stated in each name or docstring (rates in counts per second,
concentrations in kBq/mL, lengths in mm unless the name says cm).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

LN2 = math.log(2.0)
FWHM_PER_SIGMA = 2.0 * math.sqrt(2.0 * LN2)          # 2.3548...

# ---------------------------------------------------------------- photons


def decays_in_window(a0: float, t_half: float, t_start: float,
                     t_len: float) -> float:
    """Number of decays between t_start and t_start + t_len for a source of
    activity a0 at t = 0: a0/lam (e^-lam t1 - e^-lam t2).

    a0 in Bq and times in s give a number of decays; any consistent unit
    pair works (MBq and s give 1e6 decays).
    """
    lam = LN2 / t_half
    t_end = t_start + t_len
    return a0 / lam * (math.exp(-lam * t_start) - math.exp(-lam * t_end))


def photon_pairs(decays: float, beta_plus_fraction: float) -> float:
    """Annihilation photon pairs from decays (one pair per beta+)."""
    return decays * beta_plus_fraction


# ---------------------------------------------------------------- geometry


def axial_acceptance(z, afov: float, ring_diameter: float):
    """Fraction of isotropic back-to-back photon pairs from a point on the
    scanner axis at axial position z (centre = 0) that hit the detector
    cylinder at both ends:
        h = afov/2 - |z|,  f = h / sqrt(h^2 + R^2)  (0 outside the FOV).
    Same length unit for every argument.
    """
    z = np.asarray(z, dtype=float)
    r = ring_diameter / 2.0
    h = afov / 2.0 - np.abs(z)
    out = np.where(h > 0, h / np.sqrt(np.maximum(h, 0.0) ** 2 + r * r), 0.0)
    return float(out) if out.ndim == 0 else out


def line_source_acceptance(source_len: float, afov: float,
                           ring_diameter: float, n: int = 20001) -> float:
    """Mean axial acceptance over a uniform line source of length source_len
    centred in the scanner (a model of the 70-cm NEMA sensitivity source)."""
    z = np.linspace(-source_len / 2.0, source_len / 2.0, n)
    return float(np.mean(axial_acceptance(z, afov, ring_diameter)))


def sensitivity_cps_per_kBq(beta_fraction: float, eps: float,
                            geometric: float) -> float:
    """System sensitivity: counts per second per kBq = 1000 b eps^2 g
   ."""
    return 1000.0 * beta_fraction * eps * eps * geometric


def detection_efficiency(s_cps_per_kBq: float, beta_fraction: float,
                         geometric: float) -> float:
    """Single-photon detection efficiency eps backed out of a measured
    sensitivity (inverse of sensitivity_cps_per_kBq)."""
    return math.sqrt(s_cps_per_kBq / (1000.0 * beta_fraction * geometric))


# ---------------------------------------------------------------- count rates


def randoms_pair(window_s: float, s1: float, s2: float) -> float:
    """Random-coincidence rate of one detector pair, R = 2 tau S1 S2
   ; window_s is the full window 2 tau in seconds."""
    return window_s * s1 * s2


def randoms_scanner(window_s: float, pair_fraction: float,
                    singles: float) -> float:
    """Randoms of a whole scanner whose total singles rate `singles` is shared
    evenly by N detectors, a fraction f_c of all N^2/2 pairs being in
    coincidence: R = (2 tau / 2) f_c S^2."""
    return 0.5 * window_s * pair_fraction * singles * singles


def paralyzable(n_true: float, tau: float) -> float:
    """Observed rate m = n e^{-n tau} (paralyzable dead time)."""
    return n_true * math.exp(-n_true * tau)


def nonparalyzable(n_true: float, tau: float) -> float:
    """Observed rate m = n / (1 + n tau) (non-paralyzable dead time)."""
    return n_true / (1.0 + n_true * tau)


@dataclass(frozen=True)
class Scanner:
    """Teaching count-rate model of a scanner (all values tag c, A-020).

    trues     -- true-coincidence rate per kBq/mL at negligible dead time (cps)
    sf        -- scatter fraction S/(T+S)
    singles   -- total singles rate per kBq/mL (cps)
    pair_frac -- fraction of detector pairs in coincidence
    window_s  -- coincidence window 2 tau (s)
    dead_s    -- effective paralyzable dead time on the singles (s)
    """
    trues: float
    sf: float
    singles: float
    pair_frac: float
    window_s: float
    dead_s: float


def count_rates(a, sc: Scanner):
    """(T, S_c, R, singles, live) at phantom concentration a (kBq/mL).

    Live fraction per photon L = exp(-tau_d S); a coincidence needs two live
    photons, so every coincidence rate carries L^2.
    """
    a = np.asarray(a, dtype=float)
    s = sc.singles * a
    live = np.exp(-sc.dead_s * s)
    t = sc.trues * a * live ** 2
    sct = sc.sf / (1.0 - sc.sf) * t
    r = randoms_scanner(sc.window_s, sc.pair_frac, s) * live ** 2
    return t, sct, r, s * live, live


def necr(t, s, r, k: float = 1.0):
    """Noise-equivalent count rate T^2 / (T + S + k R)."""
    t, s, r = (np.asarray(x, dtype=float) for x in (t, s, r))
    return t * t / (t + s + k * r)


def necr_peak(sc: Scanner, k: float = 1.0) -> float:
    """Concentration (kBq/mL) of the NECR peak, closed form.

    With T = alpha a L^2, S = sigma T, R = beta a^2 L^2, L^2 = e^{-gamma a}:
    NECR = alpha^2 a e^{-gamma a} / (c0 + c1 a), c0 = alpha (1 + sigma),
    c1 = k beta; d ln NECR / da = 0 gives gamma c1 a^2 + gamma c0 a - c0 = 0.
    """
    alpha = sc.trues
    sigma = sc.sf / (1.0 - sc.sf)
    beta = 0.5 * sc.window_s * sc.pair_frac * sc.singles ** 2
    gamma = 2.0 * sc.dead_s * sc.singles
    c0 = alpha * (1.0 + sigma)
    c1 = k * beta
    if c1 == 0.0:
        return 1.0 / gamma
    g0 = gamma * c0
    root = math.sqrt(g0 * g0 + 4.0 * gamma * c1 * c0)
    return (-g0 + root) / (2.0 * gamma * c1)


def operating_concentration(a_inj_MBq: float, t_uptake: float, t_half: float,
                            volume_L: float) -> float:
    """Mean activity concentration (kBq/mL) of a patient at the start of the
    scan: A_inj e^{-lam t} / V (a teaching proxy for the phantom axis)."""
    a_kBq = a_inj_MBq * 1000.0 * math.exp(-LN2 / t_half * t_uptake)
    return a_kBq / (volume_L * 1000.0)


# ---------------------------------------------------------------- TOF


def tof_dx_mm(dt_ps: float, c_m_per_s: float = 299792458.0) -> float:
    """Position uncertainty along the LOR, dx = c dt / 2, in mm."""
    return c_m_per_s * dt_ps * 1e-12 / 2.0 * 1000.0


def tof_gain(d_obj_mm: float, dx_mm: float, factor: float = 1.0) -> float:
    """Effective sensitivity (variance-reduction) gain D / (factor dx)
   ; factor 1 = Budinger, 1.6 = Tomitani."""
    return d_obj_mm / (factor * dx_mm)


def gaussian_effective_length(fwhm: float) -> float:
    """Effective length 1 / int g^2 of a normalised Gaussian kernel
    g (= (int k)^2 / int k^2 for any scale k = c g): 2 sqrt(pi) sigma,
    about 1.505 FWHM."""
    sigma = fwhm / FWHM_PER_SIGMA
    return 2.0 * math.sqrt(math.pi) * sigma


def kernel_effective_length(x, k) -> float:
    """Numerical (int k)^2 / int k^2 of a sampled kernel (a check)."""
    x = np.asarray(x, dtype=float)
    k = np.asarray(k, dtype=float)
    dx = x[1] - x[0]
    return float((k.sum() * dx) ** 2 / ((k * k).sum() * dx))


# ---------------------------------------------------------------- resolution


def acollinearity_mm(ring_diameter_mm: float, coeff: float = 0.0022) -> float:
    """Acollinearity blur (FWHM, mm) = coeff x D."""
    return coeff * ring_diameter_mm


def resolution_budget(d_mm: float, range_mm: float, ring_diameter_mm: float,
                      b_mm: float = 0.0, recon: float = 1.25,
                      acol_coeff: float = 0.0022) -> dict:
    """Moses 2011 resolution at the centre of the FOV:
    Gamma = a sqrt((d/2)^2 + s^2 + (coeff D)^2 + b^2)."""
    comp = {"detector": d_mm / 2.0, "range": range_mm,
            "acollinearity": acollinearity_mm(ring_diameter_mm, acol_coeff),
            "decoding": b_mm}
    quad = math.sqrt(sum(v * v for v in comp.values()))
    return {**comp, "quadrature": quad, "total": recon * quad}


def rc_sphere_centre(diameter: float, fwhm: float) -> float:
    """Recovery coefficient at the centre of a uniform sphere blurred by an
    isotropic 3-D Gaussian of the given FWHM:
    RC = erf(u/sqrt2) - sqrt(2/pi) u e^{-u^2/2}, u = R / sigma."""
    sigma = fwhm / FWHM_PER_SIGMA
    u = diameter / 2.0 / sigma
    tail = math.sqrt(2.0 / math.pi) * u * math.exp(-u * u / 2.0)
    return math.erf(u / math.sqrt(2.0)) - tail


# ---------------------------------------------------------------- SUV and dose


def suv(c_kBq_per_mL: float, a_inj_MBq: float, mass_kg: float) -> float:
    """SUV = C / (A_inj / m) with 1 g = 1 mL; A_inj decay-
    corrected to the scan time by the caller."""
    return c_kBq_per_mL / (a_inj_MBq * 1000.0 / (mass_kg * 1000.0))


def quadrature(*rel) -> float:
    """Combined relative uncertainty of independent relative components."""
    return math.sqrt(sum(x * x for x in rel))


def effective_dose(coeff_mSv_per_MBq: float, a_MBq: float) -> float:
    """E = c_E A."""
    return coeff_mSv_per_MBq * a_MBq


# ---------------------------------------------------------------- supply


def iso_count_time(t_ref: float, s_ref: float, a_ref: float, s_new: float,
                   a_new: float) -> float:
    """Acquisition time that keeps the counts s a t constant (count-limited
    regime)."""
    return t_ref * (s_ref * a_ref) / (s_new * a_new)


def capacity_per_scanner(day_hours: float, availability: float,
                         slot_min: float) -> int:
    """Patients per scanner per day (same rule as Chapter 1)."""
    return math.floor(day_hours * 60.0 * availability / slot_min)


def weighted_scores(scores: dict, weights: dict) -> dict:
    """Weighted sum of normalized (0..1) criterion scores per option."""
    return {opt: sum(weights[c] * v for c, v in sc.items())
            for opt, sc in scores.items()}


def normalize(values: dict, higher_is_better: bool = True) -> dict:
    """Linear 0..1 scaling of {option: value} (best = 1)."""
    lo, hi = min(values.values()), max(values.values())
    if hi == lo:
        return {k: 1.0 for k in values}
    if higher_is_better:
        return {k: (v - lo) / (hi - lo) for k, v in values.items()}
    return {k: (hi - v) / (hi - lo) for k, v in values.items()}


def rc_sphere_mean(diameter: float, fwhm: float, n: int = 200000,
                   seed: int = 2) -> float:
    """Mean recovery over a uniform sphere (spill-out only), Monte Carlo:
    the fraction of emission points that stay inside the sphere after an
    isotropic Gaussian displacement of the given FWHM."""
    rng = np.random.default_rng(seed)
    r = diameter / 2.0
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    p = u * (r * rng.random(n) ** (1.0 / 3.0))[:, None]
    q = p + rng.normal(scale=fwhm / FWHM_PER_SIGMA, size=(n, 3))
    return float(np.mean(np.sum(q * q, axis=1) <= r * r))


# ---------------------------------------------------------------- v4 lessons
# Annihilation, photon interactions, attenuation (sec-ch02-b-annihilation,
# sec-ch02-c-attenuation, sec-ch02-c-scatter).


def acollinearity_angle(coeff_per_D: float) -> float:
    """FWHM angle (rad) between the two photons implied by a blur coefficient
    k (blur FWHM = k D at the ring centre): blur = R delta / 2 = D delta / 4,
    so delta = 4 k."""
    return 4.0 * coeff_per_D


def compton_energy(e_keV, theta_rad, mec2_keV: float = 510.99895):
    """Energy of a photon of energy e after Compton scattering through theta
   : e' = e / (1 + (e/mec2)(1 - cos theta))."""
    th = np.asarray(theta_rad, dtype=float)
    out = e_keV / (1.0 + e_keV / mec2_keV * (1.0 - np.cos(th)))
    return float(out) if out.ndim == 0 else out


def compton_angle(e_keV: float, e_out_keV: float,
                  mec2_keV: float = 510.99895) -> float:
    """Scattering angle (rad) that leaves a photon of energy e with e_out
    (inverse of compton_energy)."""
    c = 1.0 - mec2_keV * (1.0 / e_out_keV - 1.0 / e_keV)
    return math.acos(c)


def loglog(x: float, x1: float, x2: float, y1: float, y2: float) -> float:
    """Log-log interpolation between two tabulated points."""
    s = math.log(y2 / y1) / math.log(x2 / x1)
    return y1 * (x / x1) ** s


def mixture_mu_rho(fractions: dict, mu_rho: dict) -> float:
    """Mass attenuation coefficient of a compound or mixture: the mass-
    fraction-weighted sum of its elements' coefficients."""
    return sum(w * mu_rho[el] for el, w in fractions.items())


def mass_fractions(formula: dict, atomic_weight: dict) -> dict:
    """Mass fractions of a formula {element: atoms per formula unit}."""
    tot = sum(n * atomic_weight[el] for el, n in formula.items())
    return {el: n * atomic_weight[el] / tot for el, n in formula.items()}


def interaction_probability(mu_per_cm: float, t_cm: float) -> float:
    """Probability that a photon interacts in a slab of thickness t at
    normal incidence, 1 - e^{-mu l_x}."""
    return 1.0 - math.exp(-mu_per_cm * t_cm)


def gauss_fraction(lo: float, hi: float, mean: float, fwhm: float) -> float:
    """Fraction of a Gaussian (given FWHM) that falls between lo and hi
   : [erf(z_hi) - erf(z_lo)]/2, z = (x-m)/(sqrt2 s)."""
    s = fwhm / FWHM_PER_SIGMA
    z = lambda x: (x - mean) / (math.sqrt(2.0) * s)   # noqa: E731
    return 0.5 * (math.erf(z(hi)) - math.erf(z(lo)))


# Geometry (sec-ch02-d-axial): closed form of line_source_acceptance.


def line_source_mean_closed(source_len: float, afov: float,
                            ring_diameter: float) -> float:
    """Mean axial acceptance of a centred line source:
    (1/(l/2)) [sqrt(h1^2+R^2) - sqrt(h2^2+R^2)], h1 = L/2, h2 = max(L/2 -
    l/2, 0), using d/dh sqrt(h^2+R^2) = h/sqrt(h^2+R^2)."""
    r = ring_diameter / 2.0
    h1 = afov / 2.0
    h2 = max(afov / 2.0 - source_len / 2.0, 0.0)
    return (math.hypot(h1, r) - math.hypot(h2, r)) / (source_len / 2.0)


def pair_survival(mu_per_cm: float, chord_cm: float) -> float:
    """Probability that both photons of a pair leave a uniform body without
    interaction: e^{-mu x1} e^{-mu x2} = e^{-mu D}."""
    return math.exp(-mu_per_cm * chord_cm)


def pair_response(u, d: float):
    """Relative response F_pr of two facing detectors of width d to a
    point at lateral offset u (xi in the text) on the mid-plane:
    overlap d - 2|u|."""
    u = np.asarray(u, dtype=float)
    out = np.clip(d - 2.0 * np.abs(u), 0.0, None) / d
    return float(out) if out.ndim == 0 else out


# Photon budget (sec-ch02-h-budget).


def window_weight(t_half: float, t_up: float, t_acq: float) -> float:
    """W = integral of e^{-lam t} from t_up to t_up + t_acq (time units of
    t_half): decays in the acquisition per unit injected activity
   ."""
    return decays_in_window(1.0, t_half, t_up, t_acq)


def budget_factor(b_ref: float, w_ref: float, b_x: float, w_x: float):
    """Injected-activity factor for the same number of annihilation pairs
    in the acquisition, split into its positron and
    timing parts: (total, b_ref/b_x, w_ref/w_x)."""
    pf = b_ref / b_x
    tf = w_ref / w_x
    return pf * tf, pf, tf


# NEMA sensitivity (sec-ch02-i-measure).


def fit_line(x, y):
    """Least-squares straight line y = a + b x: returns
    (a, b). Closed form from setting the two partial derivatives of the sum
    of squared residuals to zero."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    sx, sy = x.sum(), y.sum()
    sxx, sxy = (x * x).sum(), (x * y).sum()
    b = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    a = (sy - b * sx) / n
    return float(a), float(b)


# Dose (sec-ch02-j-dose).


def cumulated_decays(a0_Bq: float, t_half_s: float) -> float:
    """Total decays of a source with physical decay only: A0 / lam
   ."""
    return a0_Bq * t_half_s / LN2


def mean_absorbed_dose_mGy(n_decays: float, e_dep_MeV: float,
                           mass_kg: float) -> float:
    """Mean absorbed dose (mGy) for n decays each depositing e_dep MeV."""
    joule = n_decays * e_dep_MeV * 1.602176634e-13
    return 1000.0 * joule / mass_kg


def rc_slab_centre(width: float, fwhm: float) -> float:
    """Recovery at the centre of a uniform 1-D slab of the given width
    blurred by a Gaussian of the given FWHM: erf(w / (2 sqrt2 sigma))."""
    s = fwhm / FWHM_PER_SIGMA
    return math.erf(width / (2.0 * math.sqrt(2.0) * s))


def rc_slab_mean(width: float, fwhm: float) -> float:
    """Mean recovery over the same slab (spill-out only):
    erf(a) - (1 - e^{-a^2}) / (a sqrt(pi)), a = w / (sqrt2 sigma), from
    integrating the blurred profile over the slab."""
    s = fwhm / FWHM_PER_SIGMA
    a = width / (math.sqrt(2.0) * s)
    return math.erf(a) - (1.0 - math.exp(-a * a)) / (a * math.sqrt(math.pi))
