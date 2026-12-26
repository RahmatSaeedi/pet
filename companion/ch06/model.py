"""Chapter 6 model: neutron interactions and reactor neutron spectra.

Pure functions only (no file access); programs read the data through
inputs.py. Units: energies in eV unless the name says otherwise, cross
sections in barns, lengths in cm, number densities in 1/cm3.

Groups: number densities and macroscopic cross sections; elastic
kinematics; single-level Breit-Wigner resonances and Doppler broadening;
Maxwellian, 1/E and fission spectra; Westcott and Hogdahl conventions;
cadmium filter and cadmium ratio; slowing-down Monte Carlo.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import wofz

NA = 6.02214076e23          # 1/mol (SI exact)
BARN = 1.0e-24              # cm2
K_B = 8.617333262e-5        # eV/K (CODATA 2018, exact)
MN_EV = 939.56542052e6      # neutron rest energy, eV (CODATA 2018)
HBARC_EVFM = 197.3269804e6  # eV fm (CODATA 2018)
C_MS = 299792458.0          # m/s
E0 = 0.0253                 # eV, 2200 m/s convention
V0 = 2200.0                 # m/s
SQPI = math.sqrt(math.pi)


# ------------------------------------------------- densities and Sigma

def number_density(rho_g_cm3: float, molar_mass: float) -> float:
    """Atoms (or molecules) per cm3: N = rho N_A / M."""
    return rho_g_cm3 * NA / molar_mass


def macro(n_per_cm3: float, sigma_b: float) -> float:
    """Macroscopic cross section in 1/cm: Sigma = N sigma."""
    return n_per_cm3 * sigma_b * BARN


def mean_free_path(sigma_cm: float) -> float:
    """lambda = 1 / Sigma (cm)."""
    return 1.0 / sigma_cm


def uncollided(sigma_cm: float, x_cm: float) -> float:
    """Fraction of a normal beam that crosses thickness x without a collision."""
    return math.exp(-sigma_cm * x_cm)


def mixture_densities(rho: float, mass_frac: dict[str, float],
                      molar: dict[str, float]) -> dict[str, float]:
    """Number densities of the components of a mixture from its density
    and mass fractions: N_i = rho w_i N_A / M_i."""
    return {k: rho * w * NA / molar[k] for k, w in mass_frac.items()}


def enriched_u_molar(w235: float, m235: float, m238: float) -> float:
    """Molar mass of U with mass fraction w235 of U-235 (rest U-238)."""
    return 1.0 / (w235 / m235 + (1.0 - w235) / m238)


# ------------------------------------------------- energy and speed

def speed(e_ev: float) -> float:
    """Non-relativistic neutron speed in m/s for kinetic energy E."""
    return C_MS * math.sqrt(2.0 * e_ev / MN_EV)


def energy(v_ms: float) -> float:
    return 0.5 * MN_EV * (v_ms / C_MS) ** 2


def kt(t_k: float) -> float:
    return K_B * t_k


# ------------------------------------------------- elastic kinematics

def alpha(a: float) -> float:
    """Minimum E'/E in one elastic collision: ((A-1)/(A+1))^2."""
    return ((a - 1.0) / (a + 1.0)) ** 2


def xi(a: float) -> float:
    """Average logarithmic energy decrement (isotropic CM scattering)."""
    if abs(a - 1.0) < 1e-12:
        return 1.0
    al = alpha(a)
    return 1.0 + al * math.log(al) / (1.0 - al)


def xi_approx(a: float) -> float:
    """Approximation 2/(A + 2/3), good for A > 10."""
    return 2.0 / (a + 2.0 / 3.0)


def mean_energy_loss_fraction(a: float) -> float:
    """Average (E - E')/E = (1 - alpha)/2."""
    return 0.5 * (1.0 - alpha(a))


def mu_bar_lab(a: float) -> float:
    """Mean cosine of the scattering angle in the lab system: 2/(3A)."""
    return 2.0 / (3.0 * a)


def collisions(e_from: float, e_to: float, xi_value: float) -> float:
    """Average number of collisions to slow from e_from to e_to: ln(E1/E2)/xi."""
    return math.log(e_from / e_to) / xi_value


def xi_mixture(parts: list[tuple[float, float]]) -> float:
    """Average xi of a mixture: sum(xi_i Sigma_s,i) / sum(Sigma_s,i);
    parts = [(xi_i, Sigma_s_i)]."""
    num = sum(x * s for x, s in parts)
    den = sum(s for _, s in parts)
    return num / den


def lethargy(e: float, e_ref: float = 10.0e6) -> float:
    return math.log(e_ref / e)


def scatter_energy(e: np.ndarray, a: float, mu_cm: np.ndarray) -> np.ndarray:
    """Energy after an elastic collision with cosine mu_cm in the CM system."""
    al = alpha(a)
    return e * ((1.0 + al) + (1.0 - al) * mu_cm) / 2.0


def slowing_down_mc(a_list: list[float], weights: list[float], e_start: float,
                    e_stop: float, n: int, seed: int) -> dict:
    """Monte Carlo of elastic slowing down (no absorption, isotropic CM,
    stationary free targets). The collision partner is drawn with
    probabilities `weights` (Sigma_s shares). Returns the number of
    collisions per history and the mean lethargy gain per collision."""
    rng = np.random.default_rng(seed)
    p = np.asarray(weights, float) / sum(weights)
    a_arr = np.asarray(a_list, float)
    e = np.full(n, float(e_start))
    count = np.zeros(n, int)
    du_sum = 0.0
    du_n = 0
    alive = np.ones(n, bool)
    while alive.any():
        idx = np.nonzero(alive)[0]
        k = rng.choice(len(a_arr), size=idx.size, p=p)
        mu = rng.uniform(-1.0, 1.0, idx.size)
        al = ((a_arr[k] - 1.0) / (a_arr[k] + 1.0)) ** 2
        e_new = e[idx] * ((1.0 + al) + (1.0 - al) * mu) / 2.0
        e_new = np.maximum(e_new, 1e-300)
        du = np.log(e[idx] / e_new)
        du_sum += float(du.sum())
        du_n += idx.size
        e[idx] = e_new
        count[idx] += 1
        alive[idx] = e_new > e_stop
    return {"collisions": count, "xi_mc": du_sum / du_n}


# ------------------------------------------------- resonances (SLBW)

def pi_over_k2(e_ev: np.ndarray | float, awr: float) -> np.ndarray | float:
    """pi / k^2 in barns, k = CM wave number for target mass ratio awr."""
    k = np.sqrt(2.0 * MN_EV * np.asarray(e_ev, float)) / HBARC_EVFM * awr / (awr + 1.0)
    return math.pi / k ** 2 / 100.0      # fm2 -> b


def spin_factor(j: float, spin: float) -> float:
    """g_J = (2J+1) / (2 (2I+1))."""
    return (2.0 * abs(j) + 1.0) / (2.0 * (2.0 * spin + 1.0))


def peak_sigma0(e0: float, gn: float, gamma: float, g_j: float, awr: float) -> float:
    """Peak total resonance cross section sigma_0 = 4 pi/k^2 g_J Gn/G (b)."""
    return 4.0 * float(pi_over_k2(e0, awr)) * g_j * gn / gamma


def slbw_capture(e: np.ndarray, rows: list[list[float]], awr: float,
                 spin: float) -> np.ndarray:
    """0 K capture cross section (b): sum of single-level terms, s-wave,
    Gn(E) = Gn(|E0|) sqrt(E/|E0|) and Gg constant (rows: E0, J, Gn, Gg)."""
    e = np.asarray(e, float)
    s = np.zeros_like(e)
    pk = pi_over_k2(e, awr)
    for e0, j, gn, gg in rows:
        gj = spin_factor(j, spin)
        gne = gn * np.sqrt(e / abs(e0))
        gt = gne + gg
        s += pk * gj * gne * gg / ((e - e0) ** 2 + gt ** 2 / 4.0)
    return s


def slbw_single(e: np.ndarray, e0: float, gn: float, gg: float, g_j: float,
                awr: float, radius_fm: float) -> dict[str, np.ndarray]:
    """One s-wave single-level Breit-Wigner resonance at 0 K: capture,
    elastic (resonance + potential + interference) and total, in barns."""
    e = np.asarray(e, float)
    k = np.sqrt(2.0 * MN_EV * e) / HBARC_EVFM * awr / (awr + 1.0)   # 1/fm
    gne = gn * np.sqrt(e / e0)
    gam = gne + gg
    x = 2.0 * (e - e0) / gam
    pk = math.pi / k ** 2 / 100.0
    s0e = 4.0 * pk * g_j * gne / gam                    # peak scale at E
    cap = s0e * (gg / gam) / (1.0 + x ** 2)
    pot = 4.0 * math.pi * radius_fm ** 2 / 100.0
    # interference with potential scattering, 2 k R sin-free small-R form
    intf = s0e * (2.0 * k * radius_fm) * x / (1.0 + x ** 2)
    res_el = s0e * (gne / gam) / (1.0 + x ** 2)
    el = res_el + pot + intf
    return {"capture": cap, "elastic": el, "total": cap + el, "potential": pot}


def psi_chi(x: np.ndarray, zeta: float) -> tuple[np.ndarray, np.ndarray]:
    """Doppler line-shape functions psi(zeta, x) and chi(zeta, x) through the
    Faddeeva function:
    psi + i chi = (sqrt(pi) zeta / 2) w((zeta x + i zeta) / 2)."""
    z = (zeta * np.asarray(x, float) + 1j * zeta) / 2.0
    w = wofz(z)
    f = SQPI * zeta / 2.0
    return f * w.real, f * w.imag


def doppler_width(e0: float, t_k: float, awr: float) -> float:
    """Delta = sqrt(4 E0 kT / A) (eV)."""
    return math.sqrt(4.0 * e0 * kt(t_k) / awr)


def doppler_capture(e: np.ndarray, rows: list[list[float]], awr: float,
                    spin: float, t_k: float) -> np.ndarray:
    """Capture cross section broadened with the psi function (each level
    with its own sigma_0, Gamma and Delta; widths at E0)."""
    e = np.asarray(e, float)
    s = np.zeros_like(e)
    for e0, j, gn, gg in rows:
        if e0 <= 0.0:            # bound levels: unbroadened single-level term
            s += slbw_capture(e, [[e0, j, gn, gg]], awr, spin)
            continue
        gj = spin_factor(j, spin)
        gam = gn + gg
        s0 = peak_sigma0(e0, gn, gam, gj, awr)
        x = 2.0 * (e - e0) / gam
        if t_k <= 0.0:
            psi = 1.0 / (1.0 + x ** 2)
        else:
            zeta = gam / doppler_width(e0, t_k, awr)
            psi, _ = psi_chi(x, zeta)
        s += s0 * (gg / gam) * np.sqrt(e0 / e) * psi
    return s


def log_grid(e_lo: float, e_hi: float, rows: list[list[float]] | None = None,
             n_dec: int = 400, n_res: int = 400, width_mult: float = 60.0) -> np.ndarray:
    """Energy grid: n_dec points per decade plus dense points around each
    resonance (+- width_mult total widths)."""
    pts = [np.logspace(math.log10(e_lo), math.log10(e_hi),
                       int(n_dec * math.log10(e_hi / e_lo)) + 1)]
    for r in rows or []:
        e0, gam = r[0], r[2] + r[3]
        if e_lo < e0 < e_hi:
            lo = max(e_lo, e0 - width_mult * gam)
            hi = min(e_hi, e0 + width_mult * gam)
            pts.append(np.linspace(lo, hi, n_res))
            pts.append(e0 + np.tan(np.linspace(-1.55, 1.55, n_res)) * gam / 2.0)
    g = np.concatenate(pts)
    g = g[(g >= e_lo) & (g <= e_hi)]
    return np.unique(g)


def trapz(y: np.ndarray, x: np.ndarray) -> float:
    return float(np.sum((x[1:] - x[:-1]) * (y[1:] + y[:-1]) / 2.0))


def resonance_integral(e: np.ndarray, sigma: np.ndarray, e_cd: float,
                       e_max: float) -> float:
    """I = integral of sigma(E) dE/E from e_cd to e_max (numerical)."""
    m = (e >= e_cd) & (e <= e_max)
    return trapz(sigma[m] / e[m], e[m])


def ri_one_level(e0: float, gn: float, gg: float, g_j: float, awr: float) -> float:
    """Infinite-dilution capture RI of one narrow level:
    (pi/2) sigma_0 Gg / E0 (b)."""
    gam = gn + gg
    return math.pi / 2.0 * peak_sigma0(e0, gn, gam, g_j, awr) * gg / e0


def ri_1v_tail(sigma0: float, e_cd: float) -> float:
    """1/v part of the RI above e_cd: 2 sigma0 sqrt(E0/e_cd)."""
    return 2.0 * sigma0 * math.sqrt(E0 / e_cd)


def ri_self_shielded(e: np.ndarray, sig_c: np.ndarray, sig_t: np.ndarray,
                     sigma_d: float, e_cd: float, e_max: float,
                     sigma_p: float = 0.0) -> float:
    """Narrow-resonance self-shielded RI: integral of
    sig_c (sigma_p + sigma_d)/(sig_t + sigma_d) dE/E. sig_t is the
    absorber's own total cross section, INCLUDING its potential scattering
    sigma_p; sigma_d is the scattering of all other nuclides per absorber
    atom. Far from resonances sig_t -> sigma_p and the weight -> 1."""
    w = (sigma_p + sigma_d) / (sig_t + sigma_d)
    return resonance_integral(e, sig_c * w, e_cd, e_max)


# ------------------------------------------------- spectra

def maxwell_energy_pdf(e: np.ndarray, t_k: float) -> np.ndarray:
    """Neutron-density Maxwellian per eV: (2/sqrt(pi)) (kT)^-3/2 sqrt(E) e^(-E/kT)."""
    k = kt(t_k)
    e = np.asarray(e, float)
    return 2.0 / SQPI * k ** -1.5 * np.sqrt(e) * np.exp(-e / k)


def maxwell_flux_pdf(e: np.ndarray, t_k: float) -> np.ndarray:
    """Flux Maxwellian per eV (normalised): E/(kT)^2 e^(-E/kT)."""
    k = kt(t_k)
    e = np.asarray(e, float)
    return e / k ** 2 * np.exp(-e / k)


def v_most_probable(t_k: float) -> float:
    """v_T = sqrt(2kT/m) (m/s)."""
    return speed(kt(t_k))


def v_mean(t_k: float) -> float:
    """Mean speed of the density Maxwellian: (2/sqrt(pi)) v_T."""
    return 2.0 / SQPI * v_most_probable(t_k)


def maxwell_avg_1v(sigma0: float, t_k: float, g: float = 1.0,
                   t0_k: float = 293.6) -> float:
    """Maxwellian (flux-) averaged cross section of an absorber with 2200 m/s
    value sigma0 and Westcott factor g: (sqrt(pi)/2) g sigma0 sqrt(T0/T)."""
    return SQPI / 2.0 * g * sigma0 * math.sqrt(t0_k / t_k)


def westcott_g(e: np.ndarray, sigma: np.ndarray, t_k: float, sigma0: float) -> float:
    """Westcott g = <sigma v> / (sigma0 v0) over the density Maxwellian."""
    v = np.array([speed(x) for x in e])
    m = maxwell_energy_pdf(e, t_k)
    return trapz(sigma * v * m, e) / (sigma0 * V0)


def watt(e_mev: np.ndarray, a: float, b: float) -> np.ndarray:
    """Normalised Watt spectrum (1/MeV): C e^(-E/a) sinh(sqrt(bE))."""
    e = np.asarray(e_mev, float)
    c = 2.0 * math.exp(-a * b / 4.0) / math.sqrt(math.pi * a ** 3 * b)
    return c * np.exp(-e / a) * np.sinh(np.sqrt(b * e))


def watt_mean(a: float, b: float) -> float:
    return 1.5 * a + a * a * b / 4.0


def maxwell_fission(e_mev: np.ndarray, t_mev: float) -> np.ndarray:
    """Normalised Maxwellian fission spectrum (1/MeV): (2/sqrt(pi)) T^-3/2 sqrt(E) e^(-E/T)."""
    e = np.asarray(e_mev, float)
    return 2.0 / SQPI * t_mev ** -1.5 * np.sqrt(e) * np.exp(-e / t_mev)


def tab_mean(e: np.ndarray, chi: np.ndarray) -> float:
    """Mean energy of a lin-lin tabulated spectrum (exact for lin-lin)."""
    e, c = np.asarray(e, float), np.asarray(chi, float)
    de = e[1:] - e[:-1]
    # integral of E chi(E) over a lin-lin interval
    num = np.sum(de * (c[:-1] * (2 * e[:-1] + e[1:]) + c[1:] * (e[:-1] + 2 * e[1:])) / 6.0)
    return float(num / trapz(c, e))


def tab_fraction_above(e: np.ndarray, chi: np.ndarray, e_cut: float) -> float:
    """Fraction of a lin-lin tabulated spectrum above e_cut."""
    e, c = np.asarray(e, float), np.asarray(chi, float)
    cc = float(np.interp(e_cut, e, c))
    m = e > e_cut
    x = np.concatenate([[e_cut], e[m]])
    y = np.concatenate([[cc], c[m]])
    return trapz(y, x) / trapz(c, e)


def tab_median(e: np.ndarray, chi: np.ndarray) -> float:
    e, c = np.asarray(e, float), np.asarray(chi, float)
    cum = np.concatenate([[0.0], np.cumsum((e[1:] - e[:-1]) * (c[1:] + c[:-1]) / 2.0)])
    cum /= cum[-1]
    return float(np.interp(0.5, cum, e))


def joining(e: np.ndarray, t_k: float, mult: float) -> np.ndarray:
    """Smooth joining function of the 1/E part: 1/(1 + (mult kT/E)^7)."""
    return 1.0 / (1.0 + (mult * kt(t_k) / np.asarray(e, float)) ** 7)


# ------------------------------------------------- reaction-rate conventions

def hogdahl_rate(sigma0: float, i0: float, phi_th: float,
                 phi_epi: float) -> float:
    """Rate per target atom (1/s): sigma0 phi_th + I0 phi_epi (b -> cm2)."""
    return (sigma0 * phi_th + i0 * phi_epi) * BARN


def i0_alpha(i0: float, sigma0: float, er: float, alpha_: float,
             e_cd: float = 0.55) -> float:
    """Modified Hogdahl I0(alpha) for a 1/E^(1+alpha) epithermal flux:
    (I0 - 0.429 sigma0)/Er^alpha + 0.429 sigma0 / ((2 alpha + 1) e_cd^alpha),
    with the 1/v tail coefficient 2 sqrt(E0/e_cd)."""
    c = 2.0 * math.sqrt(E0 / e_cd)
    return (i0 - c * sigma0) / er ** alpha_ + c * sigma0 / ((2.0 * alpha_ + 1.0) * e_cd ** alpha_)


def effective_er(rows: list[list[float]], awr: float, spin: float) -> float:
    """Effective resonance energy: ln Er = sum(w_i ln E_i) / sum(w_i), with
    w_i the one-level infinite-dilution RI of level i (positive levels)."""
    ws, ls = 0.0, 0.0
    for e0, j, gn, gg in rows:
        if e0 <= 0.0:
            continue
        w = ri_one_level(e0, gn, gg, spin_factor(j, spin), awr)
        ws += w
        ls += w * math.log(e0)
    return math.exp(ls / ws)


def cd_ratio(sigma0: float, i0: float, f: float, f_cd: float = 1.0) -> float:
    """Cadmium ratio of a monitor in the Hogdahl convention:
    R_Cd = (sigma0 f + I0) / (F_Cd I0)."""
    return (sigma0 * f + i0) / (f_cd * i0)


def f_from_cd_ratio(r_cd: float, q0: float, f_cd: float = 1.0) -> float:
    """Invert R_Cd: f = (F_Cd R_Cd - 1) Q0, Q0 = I0/sigma0."""
    return (f_cd * r_cd - 1.0) * q0


def westcott_rate_per_nv0(g: float, r_sqrt_t: float, s0: float) -> float:
    """Westcott effective cross section ratio sigma_hat/sigma0 = g + r sqrt(T/T0) s0."""
    return g + r_sqrt_t * s0


# ------------------------------------------------- cadmium filter

def transmission(sigma_t_b: np.ndarray, n_per_cm3: float, t_cm: float,
                 path_factor: float = 1.0) -> np.ndarray:
    """Uncollided transmission exp(-N sigma t k) of a foil."""
    return np.exp(-n_per_cm3 * np.asarray(sigma_t_b) * BARN * t_cm * path_factor)


def equivalent_cutoff(e: np.ndarray, trans: np.ndarray) -> float:
    """Step-function cut-off giving the same rate for a 1/v detector in a 1/E
    flux: integral T(E) E^-1.5 dE = integral_{Ec}^inf E^-1.5 dE = 2/sqrt(Ec)."""
    integ = trapz(trans * e ** -1.5, e) + 2.0 / math.sqrt(e[-1])
    return (2.0 / integ) ** 2


def half_transmission_energy(e: np.ndarray, trans: np.ndarray) -> float:
    """Energy above the main resonance where the transmission rises to 0.5."""
    i = int(np.argmin(trans))
    above = np.nonzero(trans[i:] >= 0.5)[0]
    return float(e[i + above[0]]) if above.size else float("nan")


def westcott_g_resonances(rows: list[list[float]], awr: float, spin: float,
                          t_k: float, e_hi_kt: float = 40.0, n: int = 6000) -> float:
    """Westcott g(T) of a resonance absorber from its level parameters: the
    capture curve is Doppler-broadened at T and normalised to its own
    2200 m/s value at the same T."""
    k = kt(t_k)
    e = np.concatenate([np.logspace(-6, math.log10(e_hi_kt * k), n),
                        np.linspace(1e-4, e_hi_kt * k, n)])
    e = np.unique(e)
    s = doppler_capture(e, rows, awr, spin, t_k)
    s0 = float(doppler_capture(np.array([E0]), rows, awr, spin, t_k)[0])
    return westcott_g(e, s, t_k, s0)


def composite_spectrum(e: np.ndarray, phi_th: float, f: float, t_k: float,
                       join_kt: float, e_fis: float, chi_at, t0_k: float = 293.6
                       ) -> dict[str, np.ndarray]:
    """Illustrative reactor spectrum per eV: Maxwellian + joined 1/E +
    fission tail. phi_th is the conventional thermal flux n v0, f = phi_th /
    phi_e with phi_e the epithermal flux per unit lethargy; above e_fis the
    1/E part is replaced by the fission spectrum chi_at(E) (per eV), scaled
    to be continuous at e_fis."""
    e = np.asarray(e, float)
    phi_m_total = phi_th / (SQPI / 2.0 * math.sqrt(t0_k / t_k))
    mx = phi_m_total * maxwell_flux_pdf(e, t_k)
    phi_e = phi_th / f
    epi = np.where(e < e_fis, phi_e / e * joining(e, t_k, join_kt), 0.0)
    scale = phi_e / e_fis / float(chi_at(e_fis))
    fis = np.where(e >= e_fis, scale * chi_at(e), 0.0)
    return {"maxwell": mx, "epi": epi, "fission": fis, "total": mx + epi + fis,
            "phi_m_total": phi_m_total, "phi_e": phi_e}


def transmission_isotropic(tau: np.ndarray) -> np.ndarray:
    """Transmission of an isotropic incident flux through a slab of optical
    thickness tau (uncollided current ratio): 2 E3(tau)."""
    from scipy.special import expn
    return 2.0 * expn(3, np.asarray(tau, float))


def doppler_capture_total(e: np.ndarray, rows: list[list[float]], awr: float,
                          spin: float, t_k: float, radius_fm: float
                          ) -> tuple[np.ndarray, np.ndarray]:
    """Single-level capture and total cross sections broadened with psi and
    chi (s-wave, positive levels; bound levels added unbroadened to capture):
    sigma_t = sum[sigma0 (Gg/G sqrt(E0/E) + Gn/G) psi + sigma0 (2R/lambda_bar) chi]
    + 4 pi R^2."""
    e = np.asarray(e, float)
    cap = np.zeros_like(e)
    tot = np.full_like(e, 4.0 * math.pi * radius_fm ** 2 / 100.0)
    for e0, j, gn, gg in rows:
        if e0 <= 0.0:
            c = slbw_capture(e, [[e0, j, gn, gg]], awr, spin)
            cap += c
            tot += c
            continue
        gj = spin_factor(j, spin)
        gam = gn + gg
        s0 = peak_sigma0(e0, gn, gam, gj, awr)
        x = 2.0 * (e - e0) / gam
        if t_k <= 0.0:
            psi, chi = 1.0 / (1.0 + x ** 2), x / (1.0 + x ** 2)
        else:
            psi, chi = psi_chi(x, gam / doppler_width(e0, t_k, awr))
        k = math.sqrt(2.0 * MN_EV * e0) / HBARC_EVFM * awr / (awr + 1.0)
        cap += s0 * (gg / gam) * np.sqrt(e0 / e) * psi
        # sqrt(E0/E) belongs to capture (constant Gamma_gamma) only: Gamma_n falls as sqrt(E)
        tot += s0 * (gg / gam * np.sqrt(e0 / e) + gn / gam) * psi + s0 * 2.0 * k * radius_fm * chi
    return cap, tot


# ------------------------------------------------- v4 lesson helpers
HC_EVNM = 1239.84198            # h c in eV nm (CODATA 2018)
HBAR_EVS = 6.582119569e-16      # hbar in eV s (CODATA 2018)


def wavelength_nm(e_ev: float) -> float:
    """de Broglie wavelength h/p (nm), non-relativistic p = sqrt(2 m E)."""
    return HC_EVNM / math.sqrt(2.0 * MN_EV * e_ev)


def speed_relativistic(e_ev: float) -> float:
    """Exact speed (m/s) from E = (gamma - 1) m c^2."""
    x = e_ev / MN_EV                     # 1 - 1/gamma^2 without cancellation
    return C_MS * math.sqrt(x * (2.0 + x)) / (1.0 + x)


def inelastic_threshold(e_level: float, a: float) -> float:
    """Lab threshold of (n,n') to a level E1: E1 (A + 1) / A."""
    return e_level * (a + 1.0) / a


def sample_paths(sigma_cm: float, n: int, seed: int) -> np.ndarray:
    """Distances to the first collision, x = -ln(1 - z) / Sigma (cm)."""
    rng = np.random.default_rng(seed)
    return -np.log(1.0 - rng.random(n)) / sigma_cm


def lorentz(x: np.ndarray) -> np.ndarray:
    """Natural line shape 1 / (1 + x^2), x = 2 (E - E_r) / Gamma."""
    return 1.0 / (1.0 + np.asarray(x, float) ** 2)


def lifetime_s(gamma_ev: float) -> float:
    """Mean life of a level of total width Gamma: tau = hbar / Gamma (s)."""
    return HBAR_EVS / gamma_ev


def wave_number_fm(e_ev: float, awr: float) -> float:
    """CM wave number k (1/fm) of a neutron of lab energy E on mass ratio A."""
    return math.sqrt(2.0 * MN_EV * e_ev) / HBARC_EVFM * awr / (awr + 1.0)


def doppler_mc(e_r: float, t_k: float, awr: float, n: int, seed: int) -> dict:
    """Relative energies of a neutron of lab energy e_r on target atoms whose
    velocity component along the neutron path is Maxwellian (gas model).
    Returns the standard deviation of the relative energy and the
    first-order estimate sqrt(2 E kT / A)."""
    rng = np.random.default_rng(seed)
    v = speed(e_r)
    sig_v = C_MS * math.sqrt(kt(t_k) / (awr * MN_EV))     # sqrt(kT/M), m/s
    vx = rng.normal(0.0, sig_v, n)
    e_rel = 0.5 * MN_EV * ((v - vx) / C_MS) ** 2
    return {"sd": float(np.std(e_rel)), "mean": float(np.mean(e_rel)),
            "sd_formula": math.sqrt(2.0 * e_r * kt(t_k) / awr),
            "delta": doppler_width(e_r, t_k, awr)}


def lab_cosine(a: float, mu_cm: np.ndarray | float) -> np.ndarray | float:
    """Cosine of the lab scattering angle for CM cosine mu_cm:
    (1 + A mu) / sqrt(A^2 + 2 A mu + 1)."""
    mu = np.asarray(mu_cm, float)
    return (1.0 + a * mu) / np.sqrt(a * a + 2.0 * a * mu + 1.0)


def scatter_mc(a: float, n: int, seed: int) -> dict:
    """Isotropic CM scattering sampled n times: E'/E and lab cosines."""
    rng = np.random.default_rng(seed)
    mu = rng.uniform(-1.0, 1.0, n)
    ratio = scatter_energy(np.ones(n), a, mu)
    return {"ratio": ratio, "mu_lab": lab_cosine(a, mu),
            "mean_ratio": float(ratio.mean()),
            "mean_mu_lab": float(lab_cosine(a, mu).mean()),
            "mean_du": float(np.mean(-np.log(np.maximum(ratio, 1e-300))))}


def collisions_per_lethargy_mc(a: float, e_start: float, e_stop: float,
                               n: int, seed: int, edges_u: np.ndarray
                               ) -> np.ndarray:
    """Monte Carlo of slowing down in a pure non-absorbing nuclide: number
    of collisions per source neutron per unit lethargy in each bin of
    edges_u (lethargy below e_start). Theory far from the source: 1/xi."""
    rng = np.random.default_rng(seed)
    al = alpha(a)
    counts = np.zeros(edges_u.size - 1)
    e = np.full(n, float(e_start))
    alive = np.ones(n, bool)
    while alive.any():
        idx = np.nonzero(alive)[0]
        mu = rng.uniform(-1.0, 1.0, idx.size)
        e_new = e[idx] * ((1.0 + al) + (1.0 - al) * mu) / 2.0
        e_new = np.maximum(e_new, 1e-300)
        e[idx] = e_new
        live = e_new > e_stop
        u = np.log(e_start / e_new[live])
        h, _ = np.histogram(u, bins=edges_u)
        counts += h
        alive[idx] = live
    return counts / n / np.diff(edges_u)


def maxwell_speed_pdf(v: np.ndarray, t_k: float) -> np.ndarray:
    """Maxwell speed density (per m/s): 4/sqrt(pi) v^2/v_T^3 exp(-v^2/v_T^2)."""
    vt = v_most_probable(t_k)
    v = np.asarray(v, float)
    return 4.0 / SQPI * v ** 2 / vt ** 3 * np.exp(-(v / vt) ** 2)


def conventional_from_maxwell(phi_m: float, t_k: float, t0_k: float = 293.6) -> float:
    """n v0 from the true Maxwellian flux n vbar: (sqrt(pi)/2) sqrt(T0/T)."""
    return phi_m * SQPI / 2.0 * math.sqrt(t0_k / t_k)


def epi_per_lethargy(phi_group: float, e_lo: float, e_hi: float) -> float:
    """Flux per unit lethargy of a 1/E group flux between e_lo and e_hi."""
    return phi_group / math.log(e_hi / e_lo)


def bound_factor(a: float) -> float:
    """sigma_bound / sigma_free for a rigidly bound nucleus: ((A+1)/A)^2."""
    return ((a + 1.0) / a) ** 2


def one_over_e_flux(e: np.ndarray, q: float, xi_sigma_s: float) -> np.ndarray:
    """Slowing-down flux per unit energy, no absorption: q / (xi Sigma_s E)."""
    return q / (xi_sigma_s * np.asarray(e, float))


def tail_lethargy_below(e_cut: float, t_k: float, mult: float) -> float:
    """Lethargy weight of the joined 1/E tail below e_cut:
    integral_0^e_cut J(E) dE/E = (1/7) ln[1 + (e_cut / (mult kT))^7]."""
    return math.log1p((e_cut / (mult * kt(t_k))) ** 7) / 7.0


def thermal_group_split(phi_group: float, phi_epi: float, e_cut: float,
                        t_k: float, mult: float, t0_k: float = 293.6) -> dict:
    """Split a thermal group flux (below e_cut) into its Maxwellian part
    phi_M and the joined 1/E tail phi_epi * w; phi_th = n_th v0 of the
    Maxwellian part."""
    w = tail_lethargy_below(e_cut, t_k, mult)
    phi_m = phi_group - w * phi_epi
    return dict(w=w, tail=w * phi_epi, phi_m=phi_m,
                phi_th=conventional_from_maxwell(phi_m, t_k, t0_k))


def thermal_from_group_given_f(phi_group: float, f: float, e_cut: float,
                               t_k: float, mult: float,
                               t0_k: float = 293.6) -> float:
    """phi_th of a position whose group flux below e_cut and ratio f are
    known: phi_group = phi_th / c + w phi_th / f, c = n v0 / n vbar."""
    c = conventional_from_maxwell(1.0, t_k, t0_k)
    w = tail_lethargy_below(e_cut, t_k, mult)
    return phi_group / (1.0 / c + w / f)
