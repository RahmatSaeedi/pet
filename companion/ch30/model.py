"""Chapter 30 model: dose-calibrator response, gamma-spectrometry helpers,
Currie limits, half-life fits, impurity growth and GUM budgets.

Pure functions (tested in companion/tests/test_ch30_model.py). Teaching models:
every chamber, detector and budget value is a labelled teaching value or an
evaluated datum read through common.py; nothing here is a calibration setting,
an acceptance limit or a procedure.
"""
from __future__ import annotations

import functools
import math
from typing import Callable, Sequence

import numpy as np

LN2 = math.log(2.0)
E_C = 1.602176634e-19          # C, CODATA 2018 exact
M_AR = 39.948                  # g/mol, argon
R_GAS = 8.314462618            # J/(mol K)
RHO_AL = 2.699                 # g/cm3 (NIST XrayMassCoef Table 1)
RHO_PB = 11.35                 # g/cm3 (NIST XrayMassCoef Table 1)
RHO_W = 1.0                    # g/cm3 liquid water


def _tables() -> dict:
    from homayoun import data
    return data.nuclear()["qc_ch30"]["photon_tables"]


def _loglog(e_keV: float, key: str) -> float:
    t = _tables()
    x = np.log(np.array(t["energy_MeV"]) * 1000.0)
    y = np.log(np.array(t[key], dtype=float))
    if not (x[0] <= math.log(e_keV) <= x[-1]):
        raise ValueError(f"{e_keV} keV is outside the table of {key}")
    return float(math.exp(np.interp(math.log(e_keV), x, y)))


def mu_en_ar(e_keV: float) -> float:
    """Argon mass energy-absorption coefficient, cm2/g (NIST)."""
    return _loglog(e_keV, "argon_muen_rho")


def mu_al(e_keV: float) -> float:
    return _loglog(e_keV, "aluminium_mu_rho")


def mu_pb(e_keV: float) -> float:
    """Lead mass attenuation coefficient; valid above the K edge (100 keV)."""
    if e_keV < 100.0:
        raise ValueError("lead table used only above the K edge (88 keV)")
    t = _tables()
    e = np.array(t["energy_MeV"]) * 1000.0
    sel = e >= 100.0
    return float(math.exp(np.interp(math.log(e_keV), np.log(e[sel]),
                                    np.log(np.array(t["lead_mu_rho"])[sel]))))


def mu_w(e_keV: float) -> float:
    return _loglog(e_keV, "water_mu_rho")


# ------------------------------------------------------------------ chamber
def gas_density(p_atm: float, t_k: float) -> float:
    """Ideal-gas argon density, g/cm3: rho = p M / (R T)."""
    return p_atm * 101325.0 * (M_AR / 1000.0) / (R_GAS * t_k) / 1000.0


def geometry_path(z0: float, r_in: float, r_out: float, length: float,
                  n: int = 4000) -> float:
    """G(z0) = integral over the gas annulus of dV / (4 pi r^2), in cm, for a
    point source on the axis at height z0 (integral over rho done in closed
    form: (1/4) ln[(b^2 + s^2)/(a^2 + s^2)], s = z - z0)."""
    z = (np.arange(n) + 0.5) * length / n
    s2 = (z - z0) ** 2
    return float(0.25 * np.sum(np.log((r_out ** 2 + s2) / (r_in ** 2 + s2))) * length / n)


def wall_transmission(e_keV: float, t_mm: float) -> float:
    return math.exp(-mu_al(e_keV) * RHO_AL * t_mm / 10.0)


def chamber_absorbed(e_keV: float, g_cm: float, rho_gas: float) -> float:
    """Fraction of photon energy absorbed in the gas per emitted photon
    (first-order in the thin gas: mu_en rho G, with the exact 1-exp form to
    keep it below one)."""
    return 1.0 - math.exp(-mu_en_ar(e_keV) * rho_gas * g_cm)


def photon_lines(lines: Sequence[tuple[float, float]], annih: float = 0.0
                 ) -> list[tuple[float, float]]:
    out = list(lines)
    if annih > 0:
        out.append((511.0, annih))
    return out


def chamber_current_per_mbq(photons: Sequence[tuple[float, float]], g_cm: float,
                            rho_gas: float, wall_mm: float, w_ev: float,
                            transmission: Callable[[float], float] | None = None
                            ) -> float:
    """Ion current in pA per MBq: I = (e/W) sum_i P_i E_i eps_i(E_i) x 1e6 /s.
    eps_i = wall transmission x absorbed fraction (x container transmission).
    Wall-produced electrons and beta bremsstrahlung are NOT modelled."""
    total_ev = 0.0
    for e, p in photons:
        eps = wall_transmission(e, wall_mm) * chamber_absorbed(e, g_cm, rho_gas)
        if transmission is not None:
            eps *= transmission(e)
        total_ev += p * e * 1000.0 * eps
    return 1.0e6 * total_ev / w_ev * E_C * 1.0e12


@functools.lru_cache(maxsize=256)
def column_rays(z_bottom: float, height: float, radius_cm: float, wall_mm: float,
                r_in: float, r_out: float, length: float, n: int = 2 ** 18):
    """Straight 3-D rays from a uniform liquid column (radius, height, bottom at
    z_bottom) in the well: arrays of the path in the liquid, in the container
    wall (side and base, water-equivalent; open top) and in the gas annulus
    r_in < r < r_out, 0 < z < length, all in cm. Start points are uniform in
    the liquid and directions isotropic, taken from a fixed low-discrepancy
    sequence (generalised golden ratio), so the result has no random draw."""
    g = 1.0
    for _ in range(60):                     # root of g^6 = g + 1 (five dimensions)
        g = (1.0 + g) ** (1.0 / 6.0)
    i = np.arange(1, n + 1, dtype=float)
    u = [np.mod(0.5 + i * g ** -(j + 1), 1.0) for j in range(5)]
    r, phi, z = radius_cm * np.sqrt(u[0]), 2.0 * math.pi * u[1], height * u[2]
    ct, az = 2.0 * u[3] - 1.0, 2.0 * math.pi * u[4]
    st = np.sqrt(1.0 - ct * ct)
    b = r * np.cos(phi - az)                # projection of the start radius on the ray

    def to_cylinder(rc: float) -> np.ndarray:
        """Distance along the ray to the cylinder of radius rc (from inside)."""
        return (-b + np.sqrt(b * b - r * r + rc * rc)) / st

    def to_plane(up: np.ndarray, down: np.ndarray) -> np.ndarray:
        return np.where(ct > 0, up, down) / np.abs(ct)

    t = wall_mm / 10.0
    side = to_cylinder(radius_cm)
    d_liq = np.minimum(side, to_plane(height - z, z))
    inner = np.where(ct > 0, side, np.minimum(side, z / np.abs(ct)))
    outer = np.where(ct > 0, to_cylinder(radius_cm + t),
                     np.minimum(to_cylinder(radius_cm + t), (z + t) / np.abs(ct)))
    z_well = z_bottom + z
    end = np.minimum(to_cylinder(r_out), to_plane(length - z_well, z_well))
    gas = np.clip(end - to_cylinder(r_in), 0.0, None)
    return d_liq, outer - inner, gas


def column_path(rays) -> float:
    """Mean gas path of the photons of the column, cm (the volume mean of G)."""
    return float(np.mean(rays[2]))


def container_transmission(e_keV: float, rays) -> float:
    """Transmission of liquid and container wall for the photons that go on to
    the gas: <exp(-mu d) L> / <L>, d the 3-D path in water, L the gas path.
    Every interaction in water counts as a loss (narrow beam)."""
    mu = mu_w(e_keV) * RHO_W
    d_liq, d_wall, gas = rays
    return float(np.mean(np.exp(-mu * (d_liq + d_wall)) * gas) / np.mean(gas))


def collection_efficiency(a_gbq: float, a_s_gbq: float) -> float:
    return 1.0 / (1.0 + a_gbq / a_s_gbq)


def lead_transmission(e_keV: float, t_mm: float) -> float:
    return math.exp(-mu_pb(e_keV) * RHO_PB * t_mm / 10.0)


# --------------------------------------------------------- gamma spectrometry
def hpge_fwhm(e_kev: float, fano: float, w_ev: float, noise_kev: float) -> float:
    """FWHM in keV: sqrt(noise^2 + (2.355)^2 F w E)."""
    return math.sqrt(noise_kev ** 2 + (2.0 * math.sqrt(2.0 * LN2)) ** 2
                     * fano * (w_ev / 1000.0) * e_kev)


def nai_fwhm(e_kev: float, frac_662: float, e_ref: float = 661.657) -> float:
    """FWHM in keV for a scintillator whose relative resolution goes as
    1/sqrt(E): FWHM/E = frac_662 sqrt(E_ref/E)."""
    return frac_662 * math.sqrt(e_ref * e_kev)


def sigma_from_fwhm(fwhm: float) -> float:
    return fwhm / (2.0 * math.sqrt(2.0 * LN2))


def eps_peak(e_kev: float, a: float, b: float, e_c: float) -> float:
    """Teaching full-energy-peak efficiency curve (A-584)."""
    return a * (e_kev / 100.0) ** (-b) * math.exp(-(e_c / e_kev) ** 2)


def peak_to_total(e_kev: float, floor: float, amp: float, scale: float) -> float:
    return floor + amp * math.exp(-e_kev / scale)


def roi_net(g: float, b1: float, b2: float, n: int, m: int) -> tuple[float, float]:
    """Net peak area from a region of n channels with m channels on each side
    (Covell): N = G - (n/2m)(B1 + B2); u^2 = G + (n/2m)^2 (B1 + B2)."""
    f = n / (2.0 * m)
    return g - f * (b1 + b2), math.sqrt(g + f * f * (b1 + b2))


def gls_fit(x: np.ndarray, y: np.ndarray, cov: np.ndarray, deg: int):
    """Generalised least squares of y = sum_k beta_k x^k, covariance cov of y:
    beta = (X' C^-1 X)^-1 X' C^-1 y, cov(beta) = (X' C^-1 X)^-1.
    Returns beta, cov_beta, chi2, dof."""
    xm = np.vander(x, deg + 1, increasing=True)
    ci = np.linalg.inv(cov)
    a = xm.T @ ci @ xm
    cb = np.linalg.inv(a)
    beta = cb @ (xm.T @ ci @ y)
    r = y - xm @ beta
    return beta, cb, float(r @ ci @ r), len(y) - deg - 1


def poly_eval(beta: np.ndarray, cov_beta: np.ndarray, x: float) -> tuple[float, float]:
    v = np.array([x ** k for k in range(len(beta))])
    return float(v @ beta), float(math.sqrt(v @ cov_beta @ v))


def sum_loss_factor(eps_total_other: float, p_follow: float) -> float:
    """Peak survival factor for a line whose cascade partner follows with
    probability p_follow (emission x not converted) and is detected anywhere
    with total efficiency eps_total_other: C_loss = 1 - p eps_t."""
    return 1.0 - p_follow * eps_total_other


def decay_during_count(lam: float, t_real: float) -> float:
    """Factor lam t / (1 - e^{-lam t}): counts if the activity stayed at its
    start value, divided by the counts actually taken (>= 1)."""
    return lam * t_real / (1.0 - math.exp(-lam * t_real))


# ------------------------------------------------------------ detection limits
def currie(b_counts: float, ratio: float = 1.0, k_a: float = 1.645,
           k_b: float = 1.645) -> tuple[float, float, float]:
    """(sigma0, L_C, L_D) in net counts. b_counts: expected background in the
    sample window; ratio = t_g/t_b (equal-size sideband: n/2m). sigma0^2 =
    B (1 + ratio); L_C = k_a sigma0; L_D = L_C + k_b sigma_D with
    sigma_D^2 = L_D + sigma0^2 (closed form k^2 + 2 L_C for k_a = k_b)."""
    s0 = math.sqrt(b_counts * (1.0 + ratio))
    lc = k_a * s0
    if abs(k_a - k_b) < 1e-12:
        return s0, lc, k_b * k_b + 2.0 * lc
    ld = lc
    for _ in range(200):
        ld = lc + k_b * math.sqrt(ld + s0 * s0)
    return s0, lc, ld


def activity_limit(l_counts: float, eps: float, intensity: float,
                   t_live_s: float, factor: float = 1.0) -> float:
    """Activity (Bq) corresponding to net counts L: L / (eps I t) x factor."""
    return l_counts / (eps * intensity * t_live_s) * factor


def background_counts(b_fn: Callable[[float], float], e_kev: float, fwhm: float,
                      window_factor: float, t_s: float) -> float:
    """Expected counts of a continuum b(E) [cps/keV] over a window of
    window_factor x FWHM centred on the line."""
    return b_fn(e_kev) * window_factor * fwhm * t_s


# ----------------------------------------------------------------- half-life
def wls_exp(t: np.ndarray, n: np.ndarray):
    """Weighted least squares of ln N = c - lam t with Var(ln N) = 1/N.
    Returns lam, c, cov (2x2 for (c, lam) in that order of parameters of
    y = c + s t, s = -lam), chi2, dof and normalised residuals."""
    y = np.log(n)
    w = n.astype(float)
    sw = w.sum()
    sx = (w * t).sum()
    sxx = (w * t * t).sum()
    sy = (w * y).sum()
    sxy = (w * t * y).sum()
    d = sw * sxx - sx * sx
    c = (sxx * sy - sx * sxy) / d
    s = (sw * sxy - sx * sy) / d
    cov = np.array([[sxx, -sx], [-sx, sw]]) / d
    res = (y - c - s * t) * np.sqrt(w)
    return -s, c, cov, float(np.sum(res ** 2)), len(t) - 2, res


def half_life_from_lambda(lam: float, u_lam: float) -> tuple[float, float]:
    return LN2 / lam, LN2 / lam * u_lam / lam


def runs(res: np.ndarray) -> int:
    """Number of sign runs of the residuals."""
    s = np.sign(res)
    s = s[s != 0]
    return int(1 + np.sum(s[1:] != s[:-1]))


def expected_runs(n_pos: int, n_neg: int) -> tuple[float, float]:
    n = n_pos + n_neg
    mu = 1.0 + 2.0 * n_pos * n_neg / n
    var = 2.0 * n_pos * n_neg * (2.0 * n_pos * n_neg - n) / (n * n * (n - 1.0))
    return mu, math.sqrt(var)


def fit_exp_plus_const(t: np.ndarray, n: np.ndarray, lam0: float):
    """Poisson maximum likelihood of N = a e^{-lam t} + c (Gauss-Newton on the
    weighted normal equations, weights 1/N_model). Returns a, lam, c, cov, chi2."""
    from scipy.optimize import least_squares
    a0 = float(n[0])

    def resid(p):
        a, lam, c = p
        mdl = a * np.exp(-lam * t) + c
        return (n - mdl) / np.sqrt(np.maximum(mdl, 1.0))

    sol = least_squares(resid, [a0, lam0, 1.0], x_scale=[a0, lam0, 1.0])
    jac = sol.jac
    cov = np.linalg.inv(jac.T @ jac)
    return sol.x[0], sol.x[1], sol.x[2], cov, float(np.sum(sol.fun ** 2))


# ------------------------------------------------------------------- purity
def ratio_after(r0: float, l_main: float, l_imp: float, t) -> float:
    """Activity ratio impurity/main for two free exponentials
    (same relation as Chapter 4's ratio_growth)."""
    return r0 * np.exp((l_main - l_imp) * np.asarray(t, dtype=float))


def share_from_ratio(rho):
    """Impurity share of the TOTAL activity from the ratio to the product."""
    rho = np.asarray(rho, dtype=float)
    return rho / (1.0 + rho)


def ratio_from_share(s):
    s = np.asarray(s, dtype=float)
    return s / (1.0 - s)


def mo_tc_ratio(x_e: float, l_mo: float, l_tc: float, b: float, t) -> np.ndarray:
    """A(Mo-99)/A(Tc-99m) in an eluate left standing after elution (Chapter 4
    eq-ch04-breakthrough-regrowth): X = x e^D / (1 + K x (e^D - 1)),
    D = (l_tc - l_mo) t, K = b l_tc / (l_tc - l_mo)."""
    k = b * l_tc / (l_tc - l_mo)
    e = np.exp((l_tc - l_mo) * np.asarray(t, dtype=float))
    return x_e * e / (1.0 + k * x_e * (e - 1.0))


# ---------------------------------------------------------------------- GUM
def gum_combine(sens: Sequence[float], u: Sequence[float]) -> tuple[float, list[float]]:
    """u_c^2 = sum (c_i u_i)^2 for independent inputs. Returns u_c and the
    contributions c_i u_i."""
    cont = [c * x for c, x in zip(sens, u)]
    return math.sqrt(sum(v * v for v in cont)), cont


def variance_shares(cont: Sequence[float]) -> list[float]:
    tot = sum(v * v for v in cont)
    return [v * v / tot for v in cont]


def welch_satterthwaite(uc: float, cont: Sequence[float], dof: Sequence[float]) -> float:
    s = sum(v ** 4 / d for v, d in zip(cont, dof) if math.isfinite(d))
    return uc ** 4 / s if s > 0 else math.inf


def t_factor(dof: float, p: float = 0.9545) -> float:
    if not math.isfinite(dof):
        from scipy.stats import norm
        return float(norm.ppf(0.5 + p / 2))
    from scipy.stats import t
    return float(t.ppf(0.5 + p / 2, dof))


def mc_ratio_model(f: Callable[..., np.ndarray], samplers: Sequence[Callable],
                   n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return f(*[s(rng, n) for s in samplers])


def compare_en(x1: float, u1: float, x2: float, u2: float, rho: float = 0.0) -> float:
    """Normalised difference (x1-x2)/sqrt(u1^2+u2^2-2 rho u1 u2) (k = 1 inputs)."""
    return (x1 - x2) / math.sqrt(u1 * u1 + u2 * u2 - 2.0 * rho * u1 * u2)
