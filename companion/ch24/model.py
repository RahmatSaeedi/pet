"""Chapter 24 model: research-reactor materials (teaching models).

Pure functions only (tests call them; programs print their results).
Units: energies in eV unless the name says MeV; lengths in cm unless the
name says um or mm; times in s unless the name says d or a; cross sections
in barns (BARN converts to cm^2).

Groups (lesson letters of the chapter):
  b  stress, vacancies, Arrhenius
  c  collision kinematics, Kinchin-Pease, Lindhard-Robinson, NRT, dpa
  d  transmutation of aluminium
  e  corrosion (Faraday), growth laws, Griess-type oxide history
  f  dispersion fuel: volume fractions, fission density, swelling, bubbles
  g  beryllium transmutation chain and helium-3 after shutdown
  h  helium from the nickel two-step chain
  i  attenuation of the fast flux in water
"""
from __future__ import annotations

import math

import numpy as np

K_B = 8.617333262e-05          # eV/K (CODATA 2018, data constants k_B_eV_per_K)
N_A = 6.02214076e+23           # 1/mol (CODATA 2018)
F_FARADAY = 96485.33212        # C/mol = N_A e (CODATA 2018 exact product)
BARN = 1.0e-24                 # cm^2
SEC_PER_A = 365.25 * 86400.0
SEC_PER_D = 86400.0


# ------------------------------------------------------------------ b basics

def number_density(rho_g_cm3: float, molar_mass: float) -> float:
    """Atoms per cm^3: rho N_A / M."""
    return rho_g_cm3 * N_A / molar_mass


def macro(n_per_cm3: float, sigma_b: float) -> float:
    """Macroscopic cross section 1/cm: N sigma."""
    return n_per_cm3 * sigma_b * BARN


def mixture_sigma_a(rho: float, parts: dict[str, tuple[float, float, float]]) -> float:
    """Sigma_a (1/cm) of an alloy of density rho (g/cm3).

    parts: element -> (mass fraction, molar mass g/mol, sigma_a barn)."""
    return sum(rho * w / m * N_A * s * BARN for w, m, s in parts.values())


def thermal_stress(e_mod: float, alpha: float, d_t: float, nu: float,
                   biaxial: bool = True) -> float:
    """Stress (same unit as e_mod) in a layer whose free thermal strain
    alpha dT is fully prevented: E alpha dT/(1 - nu) in two directions
    (a plate held at its edges), E alpha dT in one direction (a bar)."""
    s = e_mod * alpha * d_t
    return s / (1.0 - nu) if biaxial else s


def vacancy_fraction(e_f_ev: float, t_k: float) -> float:
    """Equilibrium vacancy fraction exp(-E_f / k T) (entropy factor 1)."""
    return math.exp(-e_f_ev / (K_B * t_k))


def arrhenius(pre: float, q_ev: float, t_k: float) -> float:
    """k = pre exp(-Q / k T)."""
    return pre * math.exp(-q_ev / (K_B * t_k))


def activation_energy(k1: float, t1_k: float, k2: float, t2_k: float) -> float:
    """Q (eV) from two rates: ln(k2/k1) = (Q/k)(1/T1 - 1/T2)."""
    return K_B * math.log(k2 / k1) / (1.0 / t1_k - 1.0 / t2_k)


def homologous(t_k: float, t_melt_k: float) -> float:
    return t_k / t_melt_k


# ------------------------------------------------------------- c dpa model

def t_max_factor(a: float) -> float:
    """Largest fraction of the neutron energy given to a nucleus of mass
    ratio a (head-on elastic collision): 4a/(1+a)^2."""
    return 4.0 * a / (1.0 + a) ** 2


def mean_recoil_elastic(e: float, a: float, a1: float = 0.0) -> float:
    """Mean recoil energy for elastic scattering with CM Legendre
    coefficient a1 (a1 = 0: isotropic): T_max (1 - a1) / 2."""
    return t_max_factor(a) * e * (1.0 - a1) / 2.0


def lindhard_k(z: int, a_mass: float) -> float:
    """Lindhard electronic-stopping constant for a self-ion (Robinson fit)."""
    return 0.1337 * z ** (1.0 / 6.0) * math.sqrt(z / a_mass)


HBAR_C_EV_A = 1973.269804      # eV Angstrom (CODATA 2018 hbar c = 197.3269804 MeV fm)
ALPHA_FS = 0.0072973525693     # fine-structure constant (CODATA 2018)
ME_C2_EV = 0.51099895e6        # electron rest energy, eV (CODATA 2018)
E2_EV_A = 14.39964             # e^2/(4 pi eps0), eV Angstrom (CODATA 2018)
A0_A = HBAR_C_EV_A / (ALPHA_FS * ME_C2_EV)   # Bohr radius, 0.529177 Angstrom


def screening_length(z1: int, z2: int) -> float:
    """Lindhard screening length (Angstrom): (9 pi^2/128)^(1/3) a0 /
    sqrt(Z1^(2/3) + Z2^(2/3))."""
    return (9.0 * math.pi ** 2 / 128.0) ** (1.0 / 3.0) * A0_A / math.sqrt(
        z1 ** (2.0 / 3.0) + z2 ** (2.0 / 3.0))


def lindhard_el(z: int) -> float:
    """Energy unit E_L (eV) of the reduced energy eps = T/E_L for a recoil
    moving in its own lattice (Z1 = Z2 = Z, A1 = A2):
    eps = (A2/(A1+A2)) T a/(Z1 Z2 e^2) = T a/(2 Z^2 e^2)."""
    return 2.0 * z * z * E2_EV_A / screening_length(z, z)


def damage_energy(t: np.ndarray | float, z: int, a_mass: float):
    """Damage energy T_dam = T / (1 + k g(eps)) (Lindhard partition,
    Robinson's analytic fit used by NRT); eps = T / E_L,
    g = 3.4008 eps^(1/6) + 0.40244 eps^(3/4) + eps."""
    t = np.asarray(t, float)
    eps = t / lindhard_el(z)
    g = 3.4008 * eps ** (1.0 / 6.0) + 0.40244 * eps ** 0.75 + eps
    return t / (1.0 + lindhard_k(z, a_mass) * g)


def kinchin_pease(t: np.ndarray | float, e_d: float):
    """Kinchin-Pease displacements: 0 below E_d, 1 up to 2 E_d, T/(2E_d)."""
    t = np.asarray(t, float)
    return np.where(t < e_d, 0.0, np.where(t < 2.0 * e_d, 1.0, t / (2.0 * e_d)))


def nrt(t_dam: np.ndarray | float, e_d: float):
    """NRT displacements from the damage energy: 0 below E_d, 1 up to
    2E_d/0.8, then 0.8 T_dam/(2 E_d)."""
    t = np.asarray(t_dam, float)
    return np.where(t < e_d, 0.0,
                    np.where(t < 2.0 * e_d / 0.8, 1.0, 0.8 * t / (2.0 * e_d)))


def arc_efficiency(t_dam: np.ndarray | float, e_d: float, b: float, c: float):
    """arc-dpa efficiency xi(T_dam) = (1 - c)/(2E_d/0.8)^b T_dam^b + c above
    2E_d/0.8, 1 below (Nordlund et al. 2018, Eqs. 6-7)."""
    t = np.asarray(t_dam, float)
    t0 = 2.0 * e_d / 0.8
    xi = (1.0 - c) / t0 ** b * np.maximum(t, t0) ** b + c
    return np.where(t < t0, 1.0, xi)


def nu_arc(t: np.ndarray | float, z: int, a_mass: float, e_d: float,
           b: float, c: float):
    """arc-dpa displacements per recoil: NRT times the efficiency."""
    td = damage_energy(t, z, a_mass)
    return nrt(td, e_d) * arc_efficiency(td, e_d, b, c)


def nu_nrt(t: np.ndarray | float, z: int, a_mass: float, e_d: float):
    """Displacements per recoil of energy T (NRT with Lindhard partition)."""
    return nrt(damage_energy(t, z, a_mass), e_d)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)


def _legendre_pdf(mu: np.ndarray, coeffs: list[float]) -> np.ndarray:
    """f(mu) = 1/2 + sum_l (2l+1)/2 a_l P_l(mu), clipped at zero."""
    c = [1.0] + list(coeffs)
    f = np.polynomial.legendre.legval(mu, [(2 * l + 1) / 2.0 * c[l] for l in range(len(c))])
    return np.clip(f, 0.0, None)


def elastic_damage(e: float, a: float, z: int, a_mass: float, e_d: float,
                   coeffs: list[float] | None = None, nu=None) -> float:
    """Mean NRT displacements per elastic collision at neutron energy e:
    integral of nu(T(mu)) f(mu) dmu, T = T_max (1 - mu)/2 (CM cosine mu)."""
    mu = _GL_X
    f = _legendre_pdf(mu, coeffs or [])
    f = f / np.sum(_GL_W * f)
    t = t_max_factor(a) * e * (1.0 - mu) / 2.0
    nu = nu or (lambda x: nu_nrt(x, z, a_mass, e_d))
    return float(np.sum(_GL_W * f * nu(t)))


def inelastic_recoil(e: float, a: float, q: float, mu) -> np.ndarray:
    """Lab recoil energy after inelastic scattering with excitation q > 0
    (eV), CM cosine mu of the recoil: a e/(1+a)^2 (1 + s^2 - 2 s mu),
    s^2 = 1 - (1+a) q / (a e). Elastic limit q = 0: T_max (1 - mu)/2."""
    s2 = 1.0 - (1.0 + a) * q / (a * e)
    if s2 <= 0.0:
        return np.zeros_like(np.asarray(mu, float))
    s = math.sqrt(s2)
    return a * e / (1.0 + a) ** 2 * (1.0 + s2 - 2.0 * s * np.asarray(mu, float))


def inelastic_damage(e: float, a: float, q: float, z: int, a_mass: float,
                     e_d: float, nu=None) -> float:
    """Mean NRT displacements per inelastic collision (isotropic CM)."""
    t = inelastic_recoil(e, a, q, _GL_X)
    nu = nu or (lambda x: nu_nrt(x, z, a_mass, e_d))
    return float(np.sum(_GL_W * 0.5 * nu(t)))


def bin_centres(edges: np.ndarray) -> np.ndarray:
    e = np.asarray(edges, float)
    return np.sqrt(e[:-1] * e[1:])


def dpa_xs(nd: dict, edges: np.ndarray, z: int, a_mass: float, e_d: float,
           anisotropic: bool = True, nu=None) -> dict[str, np.ndarray]:
    """Displacement cross section (barn) per bin from ENDF group data nd
    (keys sigma_el_b, a1..a4, sigma_inl_b, q_inl_eV, AWR). Elastic part with
    the CM Legendre coefficients, discrete inelastic part isotropic in CM
    with the sigma-weighted excitation energy. Continuum inelastic and
    charged-particle reactions are left out (stated in the text)."""
    ec = bin_centres(edges)
    a = float(nd["AWR"])
    el = np.zeros_like(ec); inl = np.zeros_like(ec)
    for i, e in enumerate(ec):
        co = [nd[f"a{k}"][i] for k in range(1, 5)] if anisotropic else []
        el[i] = nd["sigma_el_b"][i] * elastic_damage(e, a, z, a_mass, e_d, co, nu)
        q = nd["q_inl_eV"][i]
        if nd["sigma_inl_b"][i] > 0 and q > 0:
            inl[i] = nd["sigma_inl_b"][i] * inelastic_damage(e, a, q, z, a_mass, e_d, nu)
    return {"E": ec, "elastic": el, "inelastic": inl, "total": el + inl}


def lethargy_widths(edges: np.ndarray) -> np.ndarray:
    e = np.asarray(edges, float)
    return np.log(e[1:] / e[:-1])


def chi_bins(edges: np.ndarray, e_tab: np.ndarray, chi_tab: np.ndarray) -> np.ndarray:
    """Fraction of a tabulated fission spectrum (per eV) in each bin."""
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        x = np.linspace(lo, hi, 60)
        out.append(np.trapezoid(np.interp(x, e_tab, chi_tab, right=0.0), x))
    return np.array(out)


def fast_spectrum_bins(edges: np.ndarray, chi_frac: np.ndarray, phi_e: float,
                       e_join: float, phi_group: float, e_group_lo: float
                       ) -> dict[str, np.ndarray | float]:
    """Teaching model of the fast group (E > e_group_lo): a 1/E slowing-down
    part of flux per unit lethargy phi_e up to e_join, plus a fission-shaped
    part C chi(E) whose amplitude C makes the group total phi_group.
    Returns bin fluxes (n/cm2/s per bin) of both parts and C."""
    edges = np.asarray(edges, float)
    du = lethargy_widths(edges)
    lo, hi = edges[:-1], edges[1:]
    # overlap of each bin with [e_group_lo, e_join] in lethargy
    a = np.clip(np.log(np.minimum(hi, e_join) / np.maximum(lo, e_group_lo)), 0.0, None)
    slow = phi_e * a
    in_group = np.clip(np.log(hi / np.maximum(lo, e_group_lo)), 0.0, None) / du
    chi_g = chi_frac * in_group
    c = (phi_group - slow.sum()) / chi_g.sum()
    return {"slow": slow, "fission": c * chi_g, "total": slow + c * chi_g, "C": c}


def fraction_above(edges: np.ndarray, bins: np.ndarray, e_cut: float) -> float:
    """Share of the bin fluxes above e_cut (bins split in lethargy)."""
    edges = np.asarray(edges, float)
    lo, hi = edges[:-1], edges[1:]
    w = np.clip(np.log(hi / np.maximum(lo, e_cut)), 0.0, None) / np.log(hi / lo)
    return float(np.sum(bins * np.clip(w, 0, 1)) / np.sum(bins))


def dpa_rate(sigma_d_b: np.ndarray, bins: np.ndarray) -> float:
    """dpa per second: sum over bins sigma_d phi_g (barn -> cm^2)."""
    return float(np.sum(np.asarray(sigma_d_b) * np.asarray(bins)) * BARN)


# --------------------------------------------------- d aluminium transmutation

def transmuted_fraction(sigma_b: float, fluence: float) -> float:
    """Fraction of target atoms converted after fluence (n/cm2): 1 - e^{-sigma Phi}."""
    return 1.0 - math.exp(-sigma_b * BARN * fluence)


def si_weight_percent(sigma_b: float, fluence: float, m_al: float, m_si: float) -> float:
    """Silicon made from Al-27 capture, in weight percent of the metal."""
    x = transmuted_fraction(sigma_b, fluence)
    return 100.0 * x * m_si / (x * m_si + (1.0 - x) * m_al)


def appm(rate_per_atom_s: float, t_s: float) -> float:
    """Atomic parts per million produced at a constant rate per atom."""
    return rate_per_atom_s * t_s * 1.0e6


# ------------------------------------------------------- e corrosion and oxide

def faraday_recession_um_per_a(i_a_cm2: float, molar_mass: float, z: int,
                               rho: float) -> float:
    """Metal recession (um/a) for a corrosion current density i (A/cm2):
    m'' = i M/(z F) (g/cm2/s), divided by rho."""
    v_cm_s = i_a_cm2 * molar_mass / (z * F_FARADAY) / rho
    return v_cm_s * SEC_PER_A * 1.0e4


def pilling_bedworth(m_oxide: float, rho_oxide: float, n_metal: int,
                     m_metal: float, rho_metal: float) -> float:
    """Oxide volume per metal volume consumed: (M_ox rho_m)/(n M_m rho_ox)."""
    return (m_oxide * rho_metal) / (n_metal * m_metal * rho_oxide)


def power_law_thickness(x0: float, k: float, n: float, t: float) -> float:
    """Solve dx/dt = k / x^(n-1) from x0: x^n = x0^n + n k t."""
    return (x0 ** n + n * k * t) ** (1.0 / n)


def oxide_dt(q_w_cm2: float, x_um: float, k_ox_w_mk: float) -> float:
    """Temperature drop (K) across an oxide layer: q'' x / k."""
    return q_w_cm2 * 1.0e4 * x_um * 1.0e-6 / k_ox_w_mk


def oxide_history(rate_fn, x0_um: float, t_days: np.ndarray, t_w_c: float,
                  q_w_cm2: float, k_ox: float, feedback: bool = True,
                  substeps: int = 20) -> np.ndarray:
    """Integrate dx/dt = rate_fn(x_um, T_i_K) with RK4, T_i = T_w + q'' x/k
    (oxide-metal interface temperature, K) when feedback is on, else T_w.
    rate_fn returns um/day. Returns x (um) at the times t_days."""
    def f(x):
        ti = t_w_c + (oxide_dt(q_w_cm2, x, k_ox) if feedback else 0.0) + 273.15
        return rate_fn(x, ti)
    out = [x0_um]
    x = x0_um
    for t0, t1 in zip(t_days[:-1], t_days[1:]):
        h = (t1 - t0) / substeps
        for _ in range(substeps):
            k1 = f(x); k2 = f(x + h * k1 / 2); k3 = f(x + h * k2 / 2); k4 = f(x + h * k3)
            x = x + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        out.append(x)
    return np.array(out)


# ------------------------------------------------------- f dispersion fuel

def dispersion_fractions(w_u: float, rho_u_meat: float, rho_phase: float,
                         w_u_phase: float, rho_al: float) -> dict[str, float]:
    """Volume fractions of a UAlx-Al meat from its uranium density.

    w_u: uranium mass fraction of the meat; rho_u_meat: uranium mass per cm3
    of meat; rho_phase, w_u_phase: density and uranium mass fraction of the
    fuel phase; rho_al: matrix density. Porosity = 1 - phase - matrix."""
    rho_meat = rho_u_meat / w_u
    v_phase = rho_u_meat / (w_u_phase * rho_phase)
    m_al_matrix = rho_meat - rho_u_meat / w_u_phase
    v_al = m_al_matrix / rho_al
    return {"rho_meat": rho_meat, "phase": v_phase, "matrix": v_al,
            "porosity": 1.0 - v_phase - v_al}


def fission_density(mwd: float, fissions_per_mwd: float, v_meat_cm3: float) -> float:
    """Fissions per cm3 of meat."""
    return mwd * fissions_per_mwd / v_meat_cm3


def gas_volume_stp(gas_atoms_cm3: float) -> float:
    """Volume (cm3 at 0 C, 1 atm) of an ideal gas of this many atoms."""
    n_mol = gas_atoms_cm3 / N_A
    return n_mol * 8.314462618 * 273.15 / 101325.0 * 1.0e6


def thickness_increase(dv_over_v: float, t_meat: float) -> float:
    """Meat thickness increase when the swelling can go only through the
    thickness (in-plane constrained by the frame): dt = (dV/V) t."""
    return dv_over_v * t_meat


def laplace_pressure(gamma_j_m2: float, r_m: float) -> float:
    """Pressure (Pa) that balances surface tension of a bubble of radius r."""
    return 2.0 * gamma_j_m2 / r_m


def ideal_gas_pressure(n_atoms: float, t_k: float, v_m3: float) -> float:
    """p = n k T / V (Pa)."""
    return n_atoms * 1.380649e-23 * t_k / v_m3


def bubble_atoms_equilibrium(gamma_j_m2: float, r_m: float, t_k: float) -> float:
    """Ideal-gas atoms in a bubble in mechanical equilibrium: p = 2 gamma/r."""
    v = 4.0 / 3.0 * math.pi * r_m ** 3
    return laplace_pressure(gamma_j_m2, r_m) * v / (1.380649e-23 * t_k)


# ------------------------------------------------------- g beryllium chain

def be_chain_operation(n_be: float, r_alpha: float, r_2n: float,
                       s_li6_phi: float, s_he3_phi: float, lam_t: float,
                       t_s: np.ndarray) -> dict[str, np.ndarray]:
    """Atom densities per cm3 during constant-power operation from a clean
    start (Be-9 depletion neglected). He-6 decays at once to Li-6.
      dLi/dt = R_a N_Be - s_Li Li
      dT/dt  = s_Li Li - lam T + s_He3 He3       (He-3(n,p)T returns T)
      dHe3/dt = lam T - s_He3 He3
      dHe4/dt = R_a N_Be + 2 R_2n N_Be + s_Li Li
    r_alpha, r_2n: reaction rates per Be atom (1/s); s_li6_phi, s_he3_phi:
    burn rates per atom (1/s). Solved numerically (matrix exponential)."""
    from scipy.linalg import expm
    a = np.array([[-s_li6_phi, 0.0, 0.0, 0.0],
                  [s_li6_phi, -lam_t, s_he3_phi, 0.0],
                  [0.0, lam_t, -s_he3_phi, 0.0],
                  [s_li6_phi, 0.0, 0.0, 0.0]])
    b = np.array([r_alpha * n_be, 0.0, 0.0, (r_alpha + 2 * r_2n) * n_be])
    # augmented system for the constant source
    m = np.zeros((5, 5)); m[:4, :4] = a; m[:4, 4] = b
    out = {k: [] for k in ("Li6", "T", "He3", "He4")}
    y0 = np.array([0, 0, 0, 0, 1.0])
    for t in np.atleast_1d(t_s):
        y = expm(m * t) @ y0
        for k, v in zip(out, y[:4]):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def he3_after_shutdown(n_t: float, n_he3_0: float, lam_t: float,
                       t_s: np.ndarray) -> np.ndarray:
    """He-3 density after shutdown: tritium decays, nothing burns He-3:
    He3(t) = He3_0 + T0 (1 - e^{-lam t})."""
    return n_he3_0 + n_t * (1.0 - np.exp(-lam_t * np.asarray(t_s, float)))


def he3_equilibrium(lam_t: float, n_t: float, s_he3_phi: float) -> float:
    """He-3 at power when its burn-up balances its feed: lam T / (sigma phi)."""
    return lam_t * n_t / s_he3_phi


# ------------------------------------------------------- h nickel two-step

def ni_two_step_he(sig58_b: float, sig59_b: float, sig59a_b: float,
                   phi: float, t_s: np.ndarray) -> np.ndarray:
    """Helium atoms per initial Ni-58 atom from Ni-58(n,g)Ni-59(n,a):
      dN58/dt = -s58 phi N58,  dN59/dt = s58 phi N58 - s59 phi N59,
      dHe/dt = s59a phi N59   (Ni-59 decay neglected: 7.6e4 a).
    Closed form with A = s58 phi, B = s59 phi:
      N59 = A/(B - A) (e^{-At} - e^{-Bt}),
      He = s59a phi A/(B - A) [ (1 - e^{-At})/A - (1 - e^{-Bt})/B ]."""
    t = np.asarray(t_s, float)
    a = sig58_b * BARN * phi
    b = sig59_b * BARN * phi
    ca = sig59a_b * BARN * phi
    return ca * a / (b - a) * ((1 - np.exp(-a * t)) / a - (1 - np.exp(-b * t)) / b)


def ni_two_step_small(sig58_b: float, sig59a_b: float, fluence: float) -> float:
    """Small-fluence limit: He/Ni58 = (1/2) s58 s59a Phi^2."""
    return 0.5 * sig58_b * sig59a_b * (BARN * fluence) ** 2


# ------------------------------------------------------- i attenuation

def attenuated(phi0: float, x_cm: float, relax_cm: float) -> float:
    """phi0 exp(-x / L) (plane geometry, one relaxation length)."""
    return phi0 * math.exp(-x_cm / relax_cm)


# ------------------------------------------------------- e Griess and Pawel

MIL_UM = 25.4


def griess_thickness_um(t_h: float, t_s_k: float, a_mil: float,
                        p: float = 0.778, b_k: float = 4600.0) -> float:
    """Griess (ORNL-3541): X = a t^p exp(-b/T_s), X in mil -> um."""
    return a_mil * MIL_UM * t_h ** p * math.exp(-b_k / t_s_k)


def griess_rate_um_h(x_um: float, t_k: float, a_mil: float,
                     p: float = 0.778, b_k: float = 4600.0) -> float:
    """Rate form of the Griess law, valid for a temperature that changes in
    time: with n = 1/p, X^n = C^n e^{-n b/T} t, so
    dX/dt = (C^n / n) e^{-n b/T} / X^(n-1)   (um/h, C = a in um)."""
    n = 1.0 / p
    c = a_mil * MIL_UM
    return c ** n / n * math.exp(-n * b_k / t_k) / max(x_um, 1e-9) ** (n - 1.0)


def pawel_rate_um_h(x_um: float, t_c_k: float, q_mw_m2: float, n: float = 0.351,
                    k0: float = 6.992e5, b_k: float = 7592.0, cq: float = 10.0) -> float:
    """Pawel (ORNL/TM-11517): dx/dt = k/x^n, k = k0 exp(-b/(T_c + 10 q))."""
    k = k0 * math.exp(-b_k / (t_c_k + cq * q_mw_m2))
    return k / max(x_um, 1e-9) ** n


def pawel_thickness_um(t_h: float, t_c_k: float, q_mw_m2: float, x0: float = 0.0,
                       n: float = 0.351, k0: float = 6.992e5, b_k: float = 7592.0,
                       cq: float = 10.0) -> float:
    """Integrated Pawel law at constant conditions: x^(n+1) = x0^(n+1) + (n+1) k t."""
    k = k0 * math.exp(-b_k / (t_c_k + cq * q_mw_m2))
    return (x0 ** (n + 1) + (n + 1) * k * t_h) ** (1.0 / (n + 1))


# ------------------------------------------------- e revised Kim relation 2020

def kim_solubility(t_k: float, ph: float, c: dict) -> float:
    """Oxide solubility index Cs of Kim et al. (2020), Eq. (12)."""
    return math.exp(-(c["cs_const"] - c["cs_T"] / t_k)
                    * (c["cs_H2"] * ph * ph + c["cs_H1"] * ph + c["cs_H0"]))


def kim_exponent(t_k: float, ph: float, c: dict) -> float:
    """Rate-law power p of dx/dt = k / x^p, Eq. (11)."""
    return c["p_a"] + c["p_b"] * math.exp(-kim_solubility(t_k, ph, c) / c["cs0"])


def kim_thickness_um(steps, v_m_s: float, c: dict, x0: float = 1e-3) -> float:
    """Revised Kim relation over steps (days, T_s in C, q in MW/m2, pH); the
    rate constant is held over one day (Eqs. 9-17)."""
    aug = c["A_a"] + c["A_b"] / (1.0 + math.exp(-(v_m_s - c["A_v0_m_s"]) / c["A_dv_m_s"]))
    x = x0
    for days, t_c, q, ph in steps:
        t_k = t_c + 273.15
        p = kim_exponent(t_k, ph, c)
        n = max(1, int(round(days)))
        for _ in range(n):
            k_ox = c["k_ox"] - c["k_ox_slope"] * max(0.0, x - c["k_ox_x0_um"])
            k = c["k0"] * math.exp(-c["b_K"] / (t_k + aug * q / k_ox))
            x = (x ** (p + 1.0) + (p + 1.0) * k * 24.0 * days / n) ** (1.0 / (p + 1.0))
    return x


# ------------------------------------------------------- j plate thickness

def plate_growth_um(oxide_um: float, oxide_per_metal: float, meat_um: float) -> dict:
    """Thickness balance of a plate with oxide on both faces (um)."""
    lost = oxide_um / oxide_per_metal
    return {"metal_lost": 2.0 * lost, "oxide": 2.0 * oxide_um, "meat": meat_um,
            "net": 2.0 * (oxide_um - lost) + meat_um}
