"""Chapter 27 model: fission-product accounting for isotope production.

Everything here is accounting and physics of fission products: yields, decay,
the 6-day-curie convention, capacity arithmetic, enrichment bookkeeping and
long-lived inventories per unit of fission. There is NO target design, NO
processing or separation chemistry, NO enrichment or reprocessing method, NO
facility layout and NO operating limit anywhere in this module (brief 3.2).

Pure functions only (tests call them). Data come from homayoun.data.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from homayoun import data  # noqa: E402

CI_BQ = 3.7e10                 # becquerel per curie (exact by definition)
DAY_S = 86400.0
HOUR_S = 3600.0
WEEK_S = 7 * DAY_S
BARN = 1.0e-24


def lam(nuclide: str) -> float:
    """Decay constant (1/s) from the stored half-life."""
    return math.log(2.0) / data.half_life(nuclide, "s")


# --------------------------------------------------------- yields and rates
def fission_rate(power_w: float, fissions_per_joule: float) -> float:
    """Fissions per second: F = P x (fissions per joule)."""
    return power_w * fissions_per_joule


def activity_growth(f_rate: float, y: float, lam_s: float, t_s: float) -> float:
    """A(t) = F Y (1 - exp(-lam t)) in Bq: product with a yield Y that is
    available at once (no precursor delay, no loss other than decay)."""
    return f_rate * y * (1.0 - math.exp(-lam_s * t_s))


def saturation_fraction(lam_s: float, t_s: float) -> float:
    return 1.0 - math.exp(-lam_s * t_s)


def fission_rate_for_activity(a_bq: float, y: float, lam_s: float, t_s: float) -> float:
    """Inverse of activity_growth: fission rate that gives A at the end of
    an irradiation of length t."""
    return a_bq / (y * saturation_fraction(lam_s, t_s))


def yield_cum(nuc: str, fissile: str = "U-235") -> float:
    return float(data.nuclear()["fission_yields"][fissile][nuc]["cum"])


def yield_ind(nuc: str, fissile: str = "U-235") -> float:
    return float(data.nuclear()["fission_yields"][fissile][nuc]["ind"])


def yield_unc(nuc: str, fissile: str = "U-235", kind: str = "cum") -> float:
    return float(data.nuclear()["fission_yields"][fissile][nuc][kind + "_unc"])


def yield_energy(nuc: str, fissile: str, e_ev: str, kind: str = "cum") -> float:
    return float(data.nuclear()["fission_yields_energy"][fissile][nuc][e_ev][kind])


# ------------------------------------------------------------ chain models
def _chain(kind: str):
    """Chain matrix A (1/s) and source vector (atoms per fission) of the two
    mass chains used in the lessons. States are listed in the returned names.
    Upstream members faster than the first state (sub-second for A = 99,
    Sn-131 at under a minute for A = 131, under an hour for A = 133 and
    A = 147) are folded into the first state's cumulative yield (a stated
    approximation)."""
    ch = data.nuclear()["chains27"]
    fy = data.nuclear()["fission_yields"]["U-235"]
    if kind == "mo99":
        names = ["Zr-99", "Nb-99", "Nb-99m", "Mo-99"]
        lz, ln, lm, lo = (lam(n) for n in names)
        bz_g = ch["zr99_to_nb99"]["value"]
        bz_m = ch["zr99_to_nb99m"]["value"]
        bm_mo = ch["nb99m_to_mo99"]["value"]
        bm_it = ch["nb99m_it"]["value"]
        a = np.zeros((4, 4))
        a[0, 0] = -lz
        a[1, 0] = bz_g * lz
        a[2, 0] = bz_m * lz
        a[1, 1] = -ln
        a[2, 2] = -lm
        a[1, 2] = bm_it * lm
        a[3, 1] = ln
        a[3, 2] = bm_mo * lm
        a[3, 3] = -lo
        s = np.array([fy["Zr-99"]["cum"], fy["Nb-99"]["ind"], fy["Nb-99m"]["ind"],
                      fy["Mo-99"]["ind"]])
        return names, a, s
    if kind == "i131":
        names = ["Sb-131", "Te-131", "Te-131m", "I-131"]
        ls, lt, lm, li = (lam(n) for n in names)
        b_g = ch["sb131_to_te131"]["value"]
        b_m = ch["sb131_to_te131m"]["value"]
        m_i = ch["te131m_to_i131"]["value"]
        m_it = ch["te131m_it"]["value"]
        a = np.zeros((4, 4))
        a[0, 0] = -ls
        a[1, 0] = b_g * ls
        a[2, 0] = b_m * ls
        a[1, 1] = -lt
        a[2, 2] = -lm
        a[1, 2] = m_it * lm
        a[3, 1] = lt
        a[3, 2] = m_i * lm
        a[3, 3] = -li
        s = np.array([fy["Sb-131"]["cum"], fy["Te-131"]["ind"], fy["Te-131m"]["ind"],
                      fy["I-131"]["ind"]])
        return names, a, s
    if kind == "xe133":
        names = ["I-133", "Xe-133m", "Xe-133"]
        li, lm, lx = (lam(n) for n in names)
        a = np.array([[-li, 0.0, 0.0],
                      [ch["i133_to_xe133m"]["value"] * li, -lm, 0.0],
                      [ch["i133_to_xe133"]["value"] * li, lm, -lx]])
        s = np.array([fy["I-133"]["cum"], fy["Xe-133m"]["ind"], fy["Xe-133"]["ind"]])
        return names, a, s
    if kind == "pm147":
        names = ["Nd-147", "Pm-147"]
        ln, lp = (lam(n) for n in names)
        a = np.array([[-ln, 0.0], [ln, -lp]])
        s = np.array([fy["Nd-147"]["cum"], fy["Pm-147"]["ind"]])
        return names, a, s
    raise ValueError(kind)


def chain_atoms(kind: str, f_rate: float, t_s: float) -> np.ndarray:
    """Atoms of every chain member after irradiating t seconds at a constant
    fission rate (all members start at zero): the exact solution of
    dN/dt = A N + F s, taken from one matrix exponential of the augmented
    matrix [[A, F s], [0, 0]]."""
    _, a, s = _chain(kind)
    n = len(s)
    m = np.zeros((n + 1, n + 1))
    m[:n, :n] = a
    m[:n, n] = f_rate * s
    return expm(m * t_s)[:n, n]


def chain_decay(kind: str, n0: np.ndarray, t_s: float) -> np.ndarray:
    """Free decay of the chain members from the atoms n0 (no source)."""
    _, a, _ = _chain(kind)
    return expm(a * t_s) @ np.asarray(n0, float)


def chain_final_yield(kind: str) -> float:
    """Sum of the source terms of the chain = the cumulative yield of its last
    member (every path ends there)."""
    _, _, s = _chain(kind)
    return float(s.sum())


def arrival_fraction(kind: str, t_s: float) -> float:
    """Atoms of the last member that exist at t divided by the atoms that
    would exist if its cumulative yield were available at once:
    N_last(t) / (F Y_cum (1 - exp(-lam t)) / lam). F cancels."""
    names, _, s = _chain(kind)
    last = names[-1]
    atoms = chain_atoms(kind, 1.0, t_s)[-1]
    lam_l = lam(last)
    ideal = s.sum() * (1.0 - math.exp(-lam_l * t_s)) / lam_l
    return float(atoms / ideal)


# ------------------------------------------------------- the 6-day curie
def decay_factor(t_h: float, half_life_h: float) -> float:
    return 2.0 ** (-t_h / half_life_h)


def to_six_day(a_eop: float, half_life_h: float, days: float = 6.0) -> float:
    """Activity six days after EOP: A_EOP x 2^(-144 h / T1/2)."""
    return a_eop * decay_factor(24.0 * days, half_life_h)


def from_six_day(a_6d: float, half_life_h: float, days: float = 6.0) -> float:
    return a_6d / decay_factor(24.0 * days, half_life_h)


def eob_factor(delay_h: float, half_life_h: float, days: float = 6.0) -> float:
    """A_6day / A_EOB for a delay from EOB to EOP of delay_h hours."""
    return decay_factor(delay_h + 24.0 * days, half_life_h)


def loss_per_hour(half_life_h: float) -> float:
    """Fractional decay loss in one hour: 1 - 2^(-1/T1/2)."""
    return 1.0 - decay_factor(1.0, half_life_h)


def extra_day_increase(half_life_h: float) -> float:
    """Increase of the EOP activity that offsets one more day of decay."""
    return 1.0 / decay_factor(24.0, half_life_h) - 1.0


# ------------------------------------------------- demand and capacity
def demand_growth_factor(share_mature_start: float, years: float,
                         g_mature: float, g_emerging: float) -> float:
    return (share_mature_start * (1 + g_mature) ** years
            + (1 - share_mature_start) * (1 + g_emerging) ** years)


def back_out_start_share(share_mature_end: float, years: float,
                         g_mature: float, g_emerging: float) -> float:
    """Mature share at the start that evolves into the given end share."""
    pm = (1 + g_mature) ** years
    pe = (1 + g_emerging) ** years
    return share_mature_end * pe / (pm * (1 - share_mature_end) + share_mature_end * pe)


def reactor_table() -> dict:
    return data.reg("nea27.reactor_table_ndc2023")


def weekly_sum(table: dict) -> float:
    return float(sum(v["per_week"] for v in table.values()))


def yearly_sum(table: dict, how: str = "per_year") -> float:
    if how == "weeks":
        return float(sum(v["per_week"] * v["weeks"] for v in table.values()))
    return float(sum(v["per_year"] for v in table.values()))


def n_minus_one(table: dict, demand_week: float) -> dict:
    """Weekly nameplate after losing the largest unit, against demand."""
    big = max(table, key=lambda k: table[k]["per_week"])
    rest = weekly_sum(table) - table[big]["per_week"]
    return {"largest": big, "rest": rest, "margin": rest - demand_week,
            "ratio": rest / demand_week}


def required_capacity(demand_week: float, orc: float) -> float:
    """Demand plus the outage reserve (NEA 'demand + ORC')."""
    return demand_week * (1.0 + orc)


# ---------------------------------------------------- activation (n, gamma)
def avogadro() -> float:
    return data.constant("NA_per_mol")


def atoms_per_gram(abundance: float, molar_mass: float) -> float:
    return abundance * avogadro() / molar_mass


def ng_rate_per_atom(sigma0_b: float, i0_b: float, phi_th: float, f: float) -> float:
    """Rate per target atom (1/s): sigma0 phi_th + I0 phi_epi, phi_epi =
    phi_th / f. phi_th is n_th v0 (D-904) and sigma0 the 2200 m/s value; for
    a 1/v absorber with a g-factor of 1 (Mo-98) this is the book's form."""
    return (sigma0_b * phi_th + i0_b * phi_th / f) * BARN


def specific_activity_ng(rate: float, atoms_g: float, lam_s: float, t_s: float) -> float:
    """Bq per gram of target element, no burn-out (valid while rate << lam
    is NOT required; only that the product's own capture is negligible and
    the target is not depleted): A/m = R N (1 - exp(-lam t))."""
    return rate * atoms_g * (1.0 - math.exp(-lam_s * t_s))


def carrier_free_sa(mass_number: float, lam_s: float) -> float:
    """Bq per gram of a pure radionuclide: lam N_A / M."""
    return lam_s * avogadro() / mass_number


# ---------------------------------------------- enrichment accounting
def u_mass_per_u235(enrichment_pct: float) -> float:
    """Grams of uranium per gram of U-235 at a weight enrichment (the small
    mass difference of the isotopes ignored: 1/e)."""
    return 100.0 / enrichment_pct


def atom_ratio_238_235(enrichment_pct: float, m235: float, m238: float) -> float:
    """N(U-238)/N(U-235) for a weight enrichment e: (1-e) m235 / (e m238)."""
    e = enrichment_pct / 100.0
    return (1.0 - e) * m235 / (e * m238)


def captures_per_fission(n_ratio: float, sigma_c238: float, sigma_f235: float,
                         alpha235: float) -> float:
    """U-238 captures per U-235 fission in a purely thermal flux, ignoring
    resonance capture: (N238 sigma_c238) / (N235 sigma_f235). alpha235 is the
    U-235 capture-to-fission ratio (kept as a stated second-order term: the
    fission count is the denominator)."""
    return n_ratio * sigma_c238 / sigma_f235


# -------------------------------------------- long-lived inventories
def long_lived_activity(f_rate: float, y: float, lam_s: float, t_s: float) -> float:
    return activity_growth(f_rate, y, lam_s, t_s)


def activity_ratio(y_a: float, lam_a: float, y_b: float, lam_b: float, t_s: float) -> float:
    """A_a / A_b at the end of one irradiation of length t (same fission rate)."""
    return (y_a * (1 - math.exp(-lam_a * t_s))) / (y_b * (1 - math.exp(-lam_b * t_s)))


# ----------------------------------------------------- safeguards accounting
def mass_fissioned_g(fissions: float, molar_g: float) -> float:
    return fissions * molar_g / avogadro()


def inventory_balance(opening: float, receipts: float, shipments: float,
                      fissioned: float, closing: float) -> float:
    """Book inventory minus measured closing inventory (material unaccounted
    for, in the same unit): MUF = opening + receipts - shipments - fissioned
    - closing."""
    return opening + receipts - shipments - fissioned - closing
