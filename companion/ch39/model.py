"""Chapter 39 model: source term, atmospheric dispersion, dose pathways.

Pure functions (tests import this through homayoun.chapters.load(39, "model")).
SI units unless a name says otherwise.  Nothing here owns a datum: every
parameter is an argument, supplied by common.py from the register.

Gaussian family (lessons f, g, h): chi/Q in s/m^3, concentrations in Bq/m^3
when Q is in Bq/s.  Photon family (lessons i): Klein-Nishina mu, E1 and E2.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import special

G = 9.80665                 # m/s2 standard gravity (CGPM)
MEV = 1.602176634e-13       # J per MeV (CODATA 2018 exact)
N_A = 6.02214076e23         # 1/mol (CODATA 2018 exact)
R_E = 2.8179403262e-15      # m classical electron radius (CODATA 2018)


# ------------------------------------------------------------- sigma fit
def sigma_fit(c: dict, x, kind: str):
    """Log-quadratic fit sigma = exp(I + J ln x + K ln^2 x), x in m.
    c holds Iy..Kz of one stability class; kind is 'y' or 'z'."""
    lx = np.log(np.asarray(x, float))
    i, j, k = c["I" + kind], c["J" + kind], c["K" + kind]
    return np.exp(i + j * lx + k * lx * lx)


def briggs_sigma(c: dict, x):
    """Open-country formulas of Briggs (1973), x in m:
    sigma_y = ay x (1 + 0.0001 x)^(-1/2), sigma_z = az x (1 + bz x)^nz."""
    x = np.asarray(x, float)
    by = c.get("by", 0.0001)
    return c["ay"] * x / np.sqrt(1.0 + by * x), c["az"] * x * (1.0 + c["bz"] * x) ** c["nz"]


# ----------------------------------------------------------- the plume
def plume(Q, u, y, z, H, sy, sz):
    """Gaussian plume with a perfectly reflecting ground (image source at -H).
    Q source rate (Bq/s), u wind (m/s), y crosswind, z height (m)."""
    lat = np.exp(-0.5 * (y / sy) ** 2)
    vert = np.exp(-0.5 * ((z - H) / sz) ** 2) + np.exp(-0.5 * ((z + H) / sz) ** 2)
    return Q / (2.0 * math.pi * u * sy * sz) * lat * vert


def chi_q_ground(u, H, sy, sz, y=0.0):
    """Ground-level chi/Q (s/m^3) at crosswind offset y."""
    return (1.0 / (math.pi * u * sy * sz)) * np.exp(-0.5 * (y / sy) ** 2) \
        * np.exp(-0.5 * (H / sz) ** 2)


def plume_lid(Q, u, y, z, H, sy, sz, L, nimg=6):
    """Plume between the ground and a reflecting lid at height L: image sum
    (the method of images repeated), 2*nimg+1 terms."""
    lat = np.exp(-0.5 * (y / sy) ** 2)
    s = 0.0
    for n in range(-nimg, nimg + 1):
        s = s + np.exp(-0.5 * ((z - H - 2 * n * L) / sz) ** 2) \
            + np.exp(-0.5 * ((z + H - 2 * n * L) / sz) ** 2)
    return Q / (2.0 * math.pi * u * sy * sz) * lat * s


def well_mixed_chi_q(u, sy, L):
    """Limit when sigma_z >> L: uniform in z, Gaussian in y:
    chi/Q = 1/(sqrt(2 pi) u sy L)."""
    return 1.0 / (math.sqrt(2.0 * math.pi) * u * sy * L)


def sz_at_max(H):
    """Ground-level centreline chi is largest where sigma_z = H/sqrt(2)."""
    return H / math.sqrt(2.0)


def chi_q_max_value(u, H, sy_over_sz=1.0):
    """chi/Q at the maximum, for a fixed ratio sy/sz:
    2 / (e pi u H^2) * (sz/sy)."""
    return 2.0 / (math.e * math.pi * u * H * H) / sy_over_sz


def power_law_wind(u10, z, p):
    return u10 * (max(z, 1.0) / 10.0) ** p


# ------------------------------------------------------------ plume rise
def buoyancy_flux(v, d, Ts, Ta):
    """F = g v d^2 (Ts-Ta)/(4 Ts)   (m4/s3), the buoyancy flux of a round vent."""
    return G * v * d * d * (Ts - Ta) / (4.0 * Ts)


def briggs_rise(F, u, x, coeff=1.6, xstar_c=14.0, ratio=3.5):
    """Briggs-type transitional buoyant rise (m) at downwind distance x, for
    F < 55 m4/s3; frozen beyond x_f = 3.5 x*.  The 1.6 is read, x* is
    recalled (register)."""
    xs = xstar_c * F ** 0.625
    xf = ratio * xs
    xe = min(x, xf)
    return coeff * F ** (1.0 / 3.0) * xe ** (2.0 / 3.0) / u


def momentum_rise(v, d, u, coeff=3.0):
    """Final rise of a jet, 3 d (v/u - 1): nothing when the wind is faster."""
    return coeff * d * max(v / u - 1.0, 0.0)


# ----------------------------------------------------------- building wake
def wake_sigmas(sy, sz, A_b, c=0.5):
    """Wake-enhanced sigmas by adding the building cross-section in
    quadrature: sy_e^2 = sy^2 + c A/pi (same for sz)."""
    add = c * A_b / math.pi
    return math.sqrt(sy * sy + add), math.sqrt(sz * sz + add)


# --------------------------------------------- decay in flight and deposition
def decay_in_flight(lam, x, u):
    return math.exp(-lam * x / u)


def deposition_depletion(vd, u, H, szfun, x_end, n=4000):
    """Source-depletion factor Q(x)/Q0 = exp(-sqrt(2/pi) vd int dx
    exp(-H^2/(2 sz^2)) / (u sz))  for a ground-reflected plume.  Trapezoid on
    a geometric grid from 10 m (the integrand is smooth there)."""
    xs = np.geomspace(10.0, x_end, n)
    sz = szfun(xs)
    f = np.exp(-0.5 * (H / sz) ** 2) / (u * sz)
    integral = np.trapezoid(f, xs)
    return math.exp(-math.sqrt(2.0 / math.pi) * vd * integral)


def deposition_flux(vd, chi):
    """Dry deposition rate (Bq/m2/s) from ground-level air concentration."""
    return vd * chi


# ------------------------------------------------------------------- puff
def puff(Qtot, u, t, x, y, z, H, sx, sy, sz):
    """Instantaneous Gaussian puff released at t=0 from (0,0,H) and carried
    by wind u along x; ground reflected.  Qtot in Bq, result Bq/m3."""
    xc = u * t
    return Qtot / ((2 * math.pi) ** 1.5 * sx * sy * sz) \
        * np.exp(-0.5 * ((x - xc) / sx) ** 2 - 0.5 * (y / sy) ** 2) \
        * (np.exp(-0.5 * ((z - H) / sz) ** 2) + np.exp(-0.5 * ((z + H) / sz) ** 2))


def puff_time_integrated_ground(Qtot, u, y, H, sy, sz):
    """Time integral (Bq s/m3) of the puff at ground level at x: the
    sigma_x cancels and it equals Qtot/(pi u sy sz) exp(...) (a plume of
    unit duration)."""
    return Qtot / (math.pi * u * sy * sz) * math.exp(-0.5 * (y / sy) ** 2) \
        * math.exp(-0.5 * (H / sz) ** 2)


# -------------------------------------------------- sector average, annual
def sector_chi_q(u, H, sz, x, nsec=16):
    """Sector-averaged ground chi/Q for a 360/n degree sector (crosswind
    uniform inside the sector): sqrt(2/pi)/(sz u (2 pi x/n)) exp(-H^2/2sz^2)."""
    return math.sqrt(2.0 / math.pi) / (sz * u * (2.0 * math.pi * x / nsec)) \
        * math.exp(-0.5 * (H / sz) ** 2)


# -------------------------------------------------- well-mixed room (box)
def box_activity(R, lam, v, t, A0=0.0):
    """Activity (Bq) in a well-mixed volume fed by R atoms/s of a nuclide with
    decay constant lam, ventilated at v (1/s), after time t:
    N' = R - (lam+v) N, A = lam N."""
    k = lam + v
    N = R / k + (A0 / lam - R / k) * math.exp(-k * t)
    return lam * N


def box_release_rate(R, lam, v):
    """Steady release (Bq/s) through ventilation: v * A_ss = v lam R/(lam+v)."""
    return v * lam * R / (lam + v)


def box_release_integral(A0, lam, v, t_end=None, leak=None):
    """Activity released by leakage v from an initial well-mixed A0 with no
    source: integral v A0 exp(-(lam+v)t) dt = v A0/(lam+v) (to infinity)."""
    return v * A0 / (lam + v)


# --------------------------------------------------------- photon quantities
def klein_nishina_sigma(E_MeV: float) -> float:
    """Klein-Nishina total cross section per electron (m^2)."""
    a = E_MeV / 0.51099895
    if a < 1e-6:
        return 8.0 * math.pi / 3.0 * R_E ** 2
    t1 = (1 + a) / a ** 2 * (2 * (1 + a) / (1 + 2 * a) - math.log(1 + 2 * a) / a)
    t2 = math.log(1 + 2 * a) / (2 * a)
    t3 = -(1 + 3 * a) / (1 + 2 * a) ** 2
    return 2.0 * math.pi * R_E ** 2 * (t1 + t2 + t3)


def mu_air_kn(E_MeV: float, z_over_a: float, rho_kg_m3: float) -> float:
    """Linear attenuation of air (1/m) from Klein-Nishina on all electrons:
    mu = n_e sigma_KN with n_e = rho(g/m3) N_A (Z/A).  Valid where Compton
    scattering dominates (about 0.1 to 5 MeV)."""
    n_e = rho_kg_m3 * 1000.0 * N_A * z_over_a
    return n_e * klein_nishina_sigma(E_MeV)


def e1(x):
    return special.exp1(x)


def e2(x):
    return special.expn(2, x)


def cloud_kerma_semi_infinite(C, e_mev_per_decay, rho_air):
    """Photon kerma rate (Gy/s) at the ground from a semi-infinite uniform
    cloud of activity concentration C (Bq/m3): half the emission energy density
    per unit air mass (full equilibrium in an infinite medium, one half for a
    half-space)."""
    return 0.5 * C * e_mev_per_decay * MEV / rho_air


def cloud_layer_fraction(mu, h):
    """Uncollided-photon share of the half-space kerma that comes from a
    uniform layer of depth h: 1 - E2(mu h)."""
    return 1.0 - e2(mu * h)


def uncollided_over_equilibrium(mu_en_over_mu):
    """In an infinite uniform source medium the uncollided photons give
    mu_en/mu of the equilibrium kerma (the rest is scattered photons)."""
    return mu_en_over_mu


def ground_plane_uncollided(S, E_mev_per_decay, mu_en_rho, mu, h):
    """Uncollided photon kerma rate (Gy/s) at height h above an infinite plane
    of surface activity S (Bq/m2), mu_en_rho in m2/kg, mu in 1/m:
    K = S E mu_en_rho (1/2) E1(mu h)."""
    return S * E_mev_per_decay * MEV * mu_en_rho * 0.5 * special.exp1(mu * h)


# ----------------------------------------------------------- biokinetics
def effective_half_life(t_phys, t_bio):
    return t_phys * t_bio / (t_phys + t_bio)


def thyroid_dose_per_bq_intake(t_half_phys_d, e_beta_mev, e_gamma_mev, p):
    """Absorbed dose to the thyroid (Gy) per Bq taken in (one-organ model).
    Activity in the organ is f exp(-lam_eff t) per Bq intake, so the number of
    decays is f/lam_eff; each deposits e_beta (fully) + a_gamma e_gamma.
    Returns (dose Gy/Bq, effective half-life d)."""
    te = effective_half_life(t_half_phys_d, p["biological_half_life_d"])
    lam_e = math.log(2.0) / (te * 86400.0)
    decays = p["uptake_fraction"] / lam_e
    e = e_beta_mev * p["beta_absorbed_fraction"] + e_gamma_mev * p["gamma_absorbed_fraction"]
    return decays * e * MEV / p["mass_kg"], te


def lognormal(rng, median, gsd, n):
    return median * np.exp(rng.normal(0.0, math.log(gsd), n))
