r"""Chapter 50 pure model functions: water chemistry and purification.

Every function is a closed form or a short loop, in SI-like teaching units that
each docstring states.  Nothing here knows a register value: the inputs arrive
as arguments, so a test can check each function against a hand calculation.
No function returns a limit, a set point or an adequacy verdict.
"""
from __future__ import annotations

import math

# CODATA 2018 (exact in the 2019 SI); the book's constants file holds N_A and e,
# common.py builds F and R from them and passes them in where they are needed.
LN10 = math.log(10.0)


# ----------------------------------------------------------- lesson c: pH
def pkw(T_C: float, pkw25: float, dH_J_mol: float, R: float) -> float:
    """pKw at T_C by the constant-enthalpy van't Hoff form."""
    T, T0 = T_C + 273.15, 25.0 + 273.15
    return pkw25 + dH_J_mol / (R * LN10) * (1.0 / T - 1.0 / T0)


def pkw_iapws(T: float, rho: float, p: dict) -> float:
    """pKw of water at T (K) and density rho (g/cm3): IAPWS R11-24, Eqs. (2)-(4)."""
    Z = rho * math.exp(p["alpha0"] + p["alpha1"] / T + p["alpha2"] / T ** 2 * rho ** (2.0 / 3.0))
    gas = p["g0"] + p["g1"] / T + p["g2"] / T ** 2 + p["g3"] / T ** 3
    br = math.log10(1.0 + Z) - Z / (Z + 1.0) * rho * (p["beta0"] + p["beta1"] / T + p["beta2"] * rho)
    return -2.0 * p["n"] * br + gas + 2.0 * math.log10(p["Mw"] / 1000.0)


def logk_analytic(A, T: float) -> float:
    """PHREEQC analytic form of log10 K."""
    return A[0] + A[1] * T + A[2] / T + A[3] * math.log10(T) + A[4] / T ** 2 + A[5] * T ** 2


def neutral_pH(pkw_value: float) -> float:
    return 0.5 * pkw_value


def ph_of(h_mol_L: float) -> float:
    return -math.log10(h_mol_L)


# ------------------------------------------------- lesson c2: conductivity
def kappa_S_cm(c_eq_L: dict, lam: dict) -> float:
    """Kohlrausch sum kappa = sum lam_i c_i, c in eq/L, lam in S cm2/eq -> S/cm."""
    return sum(lam[k] * v for k, v in c_eq_L.items()) * 1.0e-3


def pure_water_kappa_S_cm(pkw_value: float, lam_H: float, lam_OH: float) -> float:
    c = 10.0 ** (-0.5 * pkw_value)
    return (lam_H + lam_OH) * c * 1.0e-3


def co2_pool(K_H: float, p_atm: float, Ka1: float, Kw: float):
    """Pure water in equilibrium with air CO2: (CO2aq, [H+], pH, [HCO3-]).
    Charge balance [H+] = [HCO3-] + [OH-] with [HCO3-] = Ka1 [CO2]/[H+]."""
    co2 = K_H * p_atm
    h = math.sqrt(Ka1 * co2 + Kw)
    return co2, h, -math.log10(h), Ka1 * co2 / h


def temperature_compensated(kappa_T: float, T_C: float, coeff: float) -> float:
    """Reference to 25 C with a linear coefficient per kelvin."""
    return kappa_T / (1.0 + coeff * (T_C - 25.0))


# ------------------------------------------------------- lesson c3: Nernst
def nernst_slope_mV(T_C: float, R: float, F: float) -> float:
    return R * (T_C + 273.15) * LN10 / F * 1.0e3


def ph_error_from_slope(pH: float, pH_cal: float, slope_true_mV: float, slope_used_mV: float) -> float:
    """pH read with a wrong slope after a one-point calibration at pH_cal."""
    E = (pH_cal - pH) * slope_true_mV      # mV relative to the calibration point
    return pH_cal - E / slope_used_mV - pH


# ------------------------------------------------ lesson d: oxide window
def solubility_M(pH: float, logK_acid: float, logK_base: float):
    """Two-species Al(OH)3 solubility: (acid branch, base branch, total), mol/L."""
    a = 10.0 ** (logK_acid - 3.0 * pH)
    b = 10.0 ** (logK_base + pH)
    return a, b, a + b


def solubility_minimum(logK_acid: float, logK_base: float):
    """pH and value of the minimum where the two branches have equal slope magnitude:
    d/dpH of 10^(a-3pH)+10^(b+pH) = 0  ->  3*10^(a-3pH) = 10^(b+pH)."""
    pH = (logK_acid - logK_base + math.log10(3.0)) / 4.0
    return pH, sum(solubility_M(pH, logK_acid, logK_base)[:2])


def window(threshold_M: float, logK_acid: float, logK_base: float):
    """pH interval where each branch separately stays below the threshold."""
    lo = (logK_acid - math.log10(threshold_M)) / 3.0
    hi = math.log10(threshold_M) - logK_base
    return lo, hi


AL_KEYS = ("Al3", "AlOH", "AlOH2", "AlOH3", "AlOH4")


def al_logk(sp: dict, solid: str, T_C: float = 25.0, R_kcal: float = 1.987204e-3) -> list:
    """log10 of the constants s_n in [species n] = 10^(s_n) [H+]^(3-n) over a solid Al(OH)3."""
    u = (1.0 / (T_C + 273.15) - 1.0 / 298.15) / (R_kcal * LN10)
    ks = sp[solid] - sp["dH_" + solid] * u
    out = []
    for k in AL_KEYS:
        out.append(ks + sp[k] - sp.get("dH_" + k, 0.0) * u)
    return out


def al_solubility(pH: float, logs) -> list:
    """The five dissolved aluminium species over the solid, mol/L (activity = concentration)."""
    return [10.0 ** (s - (3 - n) * pH) for n, s in enumerate(logs)]


def al_minimum(logs) -> tuple:
    """pH and value of the lowest total solubility (golden-section on a convex curve)."""
    a, b = 3.0, 10.0
    g = (math.sqrt(5.0) - 1.0) / 2.0
    f = lambda x: sum(al_solubility(x, logs))
    for _ in range(200):
        x1, x2 = b - g * (b - a), a + g * (b - a)
        if f(x1) < f(x2):
            b = x2
        else:
            a = x1
    x = 0.5 * (a + b)
    return x, f(x)


def al_window(level: float, logs) -> tuple:
    """The two pH where the total solubility crosses `level` (bisection from the minimum)."""
    pmin, smin = al_minimum(logs)
    if smin >= level:
        return pmin, pmin
    ends = []
    for far in (0.0, 14.0):
        lo, hi = pmin, far
        for _ in range(200):
            x = 0.5 * (lo + hi)
            if sum(al_solubility(x, logs)) < level:
                lo = x
            else:
                hi = x
        ends.append(0.5 * (lo + hi))
    return ends[0], ends[1]


def pilling_bedworth(M_ox: float, rho_ox: float, M_metal: float, rho_metal: float, n_metal: float = 1.0) -> float:
    """Volume of oxide per volume of metal consumed."""
    return (M_ox * rho_metal) / (n_metal * M_metal * rho_ox)


# ------------------------------------------------- lesson d2: chloride
def transport_number(c_eq: dict, lam: dict, species: str, group) -> float:
    num = lam[species] * c_eq[species]
    den = sum(lam[k] * c_eq[k] for k in group)
    return num / den


def pit_chloride_enrichment(t_Cl: float, j_A_cm2: float, depth_cm: float, D_cm2_s: float,
                            c_bulk_mol_cm3: float, F: float) -> float:
    """Steady migration-diffusion balance in a pit of depth h:
    t_Cl j / F  (migration in)  =  D c_pit / h  (diffusion out)  ->  c_pit / c_bulk."""
    c_pit = t_Cl * j_A_cm2 * depth_cm / (F * D_cm2_s)
    return c_pit / c_bulk_mol_cm3


def pit_radius_cm(t_s: float, kappa_S_cm: float, dV: float, M: float, z: int, rho: float, F: float) -> float:
    """Radius of a hemispherical pit fed only through the water: I = 2 pi kappa r dV and
    dV_pit/dt = I M/(z F rho) give r dr/dt = kappa dV M/(z F rho), so r = sqrt(2 ... t)."""
    return math.sqrt(2.0 * kappa_S_cm * dV * M / (z * F * rho) * t_s)


def stokes_m_s(d_m: float, rho_grain: float, rho_w: float, mu: float, g: float = 9.81) -> float:
    return (rho_grain - rho_w) * g * d_m ** 2 / (18.0 * mu)


# ---------------------------------------------- lesson d3: Faraday's law
def penetration_cm_per_s(j_A_cm2: float, M: float, z: int, rho: float, F: float) -> float:
    return j_A_cm2 * M / (z * F * rho)


def mass_rate_g_s(I_A: float, M: float, z: int, F: float) -> float:
    return I_A * M / (z * F)


def eq_rate_per_s(I_A: float, F: float) -> float:
    """Equivalents per second released by a current I: always I/F, whatever z."""
    return I_A / F


# ------------------------------------------------ lesson e: ion exchange
def stage_remaining_fraction(K: float, C0: float, r_Q: float) -> float:
    """Single equilibrium contact of a feed C0 (eq/L) with fresh H-form resin of
    capacity-per-solution-volume r_Q (eq/L of solution).  x = c_Na/C0 solves
        K = [y/(1-y)] * [(1-x)/x]   with   y = C0 (1-x) / r_Q
    (the H+ released equals the Na+ taken up, so the solution H+ is C0 (1-x))."""
    # K x (1-y) = y (1-x) with y = a (1-x), a = C0/r_Q:  K x (1 - a + a x) = a (1-x)^2
    a = C0 / r_Q
    # expand: K x - K a x + K a x^2 = a - 2 a x + a x^2
    # (K a - a) x^2 + (K - K a + 2 a) x - a = 0
    qa = K * a - a
    qb = K - K * a + 2.0 * a
    qc = -a
    if abs(qa) < 1e-15:
        return -qc / qb
    disc = qb * qb - 4.0 * qa * qc
    x = (-qb + math.sqrt(disc)) / (2.0 * qa)
    return x


def mixed_bed_leakage(y: float, c_H: float, K: float) -> float:
    """Na+ left in solution when the resin holds equivalent fraction y of Na and the
    solution H+ is held at c_H by the anion half of a mixed bed: from the mass action
    K = [y/(1-y)] [c_H/c_Na]."""
    return y / (1.0 - y) * c_H / K


def mtz_utilisation(t_mt_s: float, ebct_s: float) -> float:
    """Capacity used at breakthrough for a linear front of width delta = v t_mt:
    1 - delta/(2 L) = 1 - t_mt/(2 EBCT) (empty-bed contact time EBCT = L/v)."""
    return 1.0 - t_mt_s / (2.0 * ebct_s)


def bed_life_d(f_use: float, kappa_eq_L: float, V_bed_L: float, load_eq_d: float) -> float:
    return f_use * kappa_eq_L * V_bed_L / load_eq_d


# ------------------------------------------------- lesson e3: well-mixed pool
def removal_rate_per_s(eta: float, Q_m3_s: float, V_m3: float) -> float:
    return eta * Q_m3_s / V_m3


def steady_concentration(S_per_s: float, k_rem: float, lam: float, V_m3: float) -> float:
    """V dC/dt = S - (k V + lam V) C  ->  C = S / ((k + lam) V)   [per m3]"""
    return S_per_s / ((k_rem + lam) * V_m3)


def concentration_t(C0: float, C_ss: float, k_tot: float, t: float) -> float:
    return C_ss + (C0 - C_ss) * math.exp(-k_tot * t)


def time_to_factor(factor: float, k_tot: float) -> float:
    return math.log(factor) / k_tot


# ------------------------------------------------- lesson e4: ionic load
def co2_load_eq_d(kL_m_s: float, c_sat_mol_m3: float, A_m2: float) -> float:
    """CEILING of the CO2 ingress: every molecule that crosses the surface is
    removed (pool concentration kept at zero) and counts as one equivalent."""
    return kL_m_s * c_sat_mol_m3 * A_m2 * 86400.0


def makeup_load_eq_d(E_m3_d: float, kappa_uS_cm: float, lam_mean: float) -> float:
    """Equivalents per day carried by the make-up that replaces evaporation.
    c [eq/cm3] = kappa/lam; 1 m3 = 1e6 cm3."""
    c_eq_m3 = kappa_uS_cm * 1.0e-6 / lam_mean * 1.0e6
    return E_m3_d * c_eq_m3


# ------------------------------------------------------ lesson f: filtration
def beta_from_filter(lam_f_per_cm: float, depth_cm: float) -> float:
    return math.exp(lam_f_per_cm * depth_cm)


def efficiency_from_beta(beta: float) -> float:
    return 1.0 - 1.0 / beta


def particle_removed_after(n_turn: float, eta: float) -> float:
    """Fraction of a suspended load left after n_turn pool turnovers when each pass
    through the filter removes eta and the pool is well mixed: (1-eta)^n_turn is
    wrong because mixing continues; the correct continuous form is exp(-eta n)."""
    return math.exp(-eta * n_turn)


def darcy_dp_Pa(mu: float, q_m_s: float, L_m: float, k_m2: float) -> float:
    return mu * q_m_s * L_m / k_m2


def cake_dp_Pa(mu: float, q_m_s: float, alpha_m_kg: float, mass_per_area_kg_m2: float) -> float:
    return mu * q_m_s * alpha_m_kg * mass_per_area_kg_m2


# ----------------------------------------------------- lesson g: activation
def n_atoms(mass_g: float, M_g_mol: float, NA: float) -> float:
    return mass_g / M_g_mol * NA


def core_fraction(Q_m3_s: float, t_core_s: float, V_pool_m3: float) -> float:
    """Fraction of the pool water that is inside the core at any moment."""
    return Q_m3_s * t_core_s / V_pool_m3


def activation_rate_per_atom(sigma_cm2: float, phi: float, f_core: float) -> float:
    """Effective capture rate of ONE dissolved atom averaged over its pool journey."""
    return sigma_cm2 * phi * f_core


def epithermal_gain(I_b: float, sigma_b: float, phi_epi_per_lethargy: float, phi_th: float) -> float:
    """Relative extra production from the epithermal field, I phi_e / (sigma phi_th)."""
    return I_b * phi_epi_per_lethargy / (sigma_b * phi_th)


# ---------------------------------------------------- lesson g3: tritium
def tritium_atoms_per_s(D_frac_of_H: float, n_H_per_cm3: float, sigma_cm2: float, phi: float, V_cm3: float) -> float:
    return D_frac_of_H * n_H_per_cm3 * sigma_cm2 * phi * V_cm3


# ------------------------------------------------ lesson h: spent resin
def h2_mol_per_J(G_per_100eV: float, eV_J: float, NA: float) -> float:
    """mol of H2 per joule absorbed: G molecules per 100 eV."""
    return G_per_100eV / (100.0 * eV_J) / NA


def h2_volume_L(mol: float, T_K: float = 293.15, p_Pa: float = 101325.0, R: float = 8.314462618) -> float:
    return mol * R * T_K / p_Pa * 1.0e3


def lower_flammable_limit_volume(volume_L: float, fraction: float) -> float:
    """Gas volume in which `volume_L` of H2 sits at fraction `fraction` (a classroom
    ratio, not a flammability limit of record)."""
    return volume_L / fraction


# ---------------------------------------------- lesson h2: evaporation
def concentration_by_evaporation(c0: float, V_m3: float, E_m3_d: float, days: float) -> float:
    """Ions stay, water leaves: c = c0 V / (V - E t), no make-up."""
    return c0 * V_m3 / (V_m3 - E_m3_d * days)


def makeup_balance_ss(c_makeup: float, k_rem: float, E_m3_d: float, V_m3: float) -> float:
    """Pool with make-up carrying c_makeup, ions removed first-order (per day): steady state
    c = E c_makeup / (k V) with k in 1/day (the evaporated water carries no ions)."""
    return E_m3_d * c_makeup / (k_rem * V_m3)
