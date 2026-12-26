r"""Lessons h: the spent resin as a waste stream and as a gas source (h), pool
evaporation and what it does to the chemistry (h2).  Outputs expected/l_h_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report, data

RB = c.RESIN55
Q_P, ETA = RB["bypass_flow_m3_h"], RB["removal_eff"]
KAPPA, V_BED = RB["capacity_eq_per_L"], RB["bed_volume_L"]
LOAD55, F_REP = RB["ionic_load_eq_per_d"], RB["replace_at_fraction_capacity"]
CONC55 = RB["c_pool_Bq_m3"]
YEAR = 365.25 * 86400.0
MEV_J = 1.0e6 * c.EV_J


def energies_MeV(n: str) -> tuple:
    """(electron energy, photon energy) emitted per decay in MeV, from the book's decay data
    (mean beta energy x intensity; photon energy x intensity).  Auger and annihilation
    quanta are not included: the list is a LOWER bound for EC and B+ nuclides."""
    d = data.nuc(n)
    eb = 0.0
    if d.get("beta_minus"):
        eb = d["beta_minus"]["mean_keV"] * d["beta_minus"]["intensity"] / 100.0 / 1e3
    eg = sum(g["E_keV"] * g["I_pct"] / 100.0 for g in d["gammas"]) / 1e3
    return eb, eg


def loaded_activity(t_s: float, k=None):
    """Chapter 55's resin model: dA/dt = R - lam A with R = C Q eta, per nuclide."""
    out = {}
    for n, cb in CONC55.items():
        lam = c.lam_of(n)
        Rn = cb * Q_P * ETA / 3600.0
        out[n] = Rn * (1.0 - math.exp(-lam * t_s)) / lam
    return out


def integral_activity(t_s: float):
    """Time integral of A(t) from 0 to t (decays on the bed), Bq s, per nuclide."""
    out = {}
    for n, cb in CONC55.items():
        lam = c.lam_of(n)
        Rn = cb * Q_P * ETA / 3600.0
        out[n] = Rn / lam * (t_s - (1.0 - math.exp(-lam * t_s)) / lam)
    return out


def resin():
    r = Report()
    r.line("Lesson h: spent resin, its activity at changeout, and the hydrogen it makes")
    t_rep_d = m.bed_life_d(F_REP, KAPPA, V_BED, LOAD55)
    t = t_rep_d * 86400.0
    r.kv("changeout interval (Chapter 55's equation)", t_rep_d, ".1f", "d")
    r.kv("changeouts per year", 365.25 / t_rep_d, ".4f")
    mass = V_BED * c.RDOSE["bulk_density_kg_L"]
    r.kv("resin mass per changeout (A-992 density)", mass, ".2f", "kg")
    r.kv("resin mass per year", mass * 365.25 / t_rep_d, ".2f", "kg/a")
    r.kv("resin volume per year", V_BED * 365.25 / t_rep_d, ".2f", "L/a")
    A = loaded_activity(t)
    r.line()
    r.line("activity on the bed at changeout, and the energy per decay (book decay data)")
    r.line("nuclide   A MBq     E_e MeV   E_gamma MeV")
    tot = 0.0
    P = 0.0
    fg = c.RDOSE["absorbed_gamma_fraction"]
    for n, a in A.items():
        eb, eg = energies_MeV(n)
        tot += a
        P += a * (eb + fg * eg) * MEV_J
        r.line(f"{n:7s} {a / 1e6:8.3f}  {eb:8.4f}  {eg:10.4f}")
    r.kv("total at changeout", tot / 1e6, ".3f", "MBq")
    r.kv("Chapter 55 prints", 122.06, ".2f", "MBq")
    r.kv("Co-60 share", A["Co-60"] / tot, ".4f")
    r.kv("Co-60 per gram of resin", A["Co-60"] / (mass * 1e3), ".1f", "Bq/g")
    r.line()
    r.line("energy absorbed in the resin per second at changeout")
    r.kv("absorbed gamma fraction (A-992, classroom)", fg, ".2f")
    r.kv("absorbed power", P * 1e6, ".3f", "uW")
    r.kv("absorbed dose rate in the resin", P / mass * 3600.0 * 1e6, ".3f", "uGy/h")
    I = integral_activity(t)
    E_tot = 0.0
    for n, ia in I.items():
        eb, eg = energies_MeV(n)
        E_tot += ia * (eb + fg * eg) * MEV_J
    r.kv("dose accumulated by the resin over the interval", E_tot / mass, ".2f", "Gy")
    G = c.HYD["G_H2_per_100eV"]
    mol_J = m.h2_mol_per_J(G, c.EV_J, c.NA)
    r.line()
    r.kv("G(H2) (A-992, recalled)", G, ".2f", "molecules/100 eV")
    r.kv("hydrogen per absorbed Gy per kg", mol_J, ".4e", "mol/J")
    r.kv("hydrogen per Gy per kg, as a volume at 20 C", m.h2_volume_L(mol_J) * 1e3, ".4f", "mL/(Gy kg)")
    mol_year = mol_J * P * YEAR
    r.kv("hydrogen at the changeout power, per year", mol_year, ".3e", "mol/a")
    r.kv("= volume at 20 C", m.h2_volume_L(mol_year) * 1e3, ".4f", "mL/a")
    mol_all = mol_J * E_tot
    r.kv("hydrogen made over one interval", m.h2_volume_L(mol_all) * 1e3, ".4f", "mL")
    r.line()
    r.line("a closed 200 L drum, free gas 100 L: when would 4 vol % be reached?")
    V4 = 0.04 * 100.0 / (1 - 0.04)
    r.kv("hydrogen volume for 4 % in 100 L (classroom ratio)", V4, ".3f", "L")
    t_d = V4 / m.h2_volume_L(mol_J * P * 86400.0)
    r.kv("time at the changeout power", t_d, ".4e", "d")
    r.kv("time as years", t_d / 365.25, ".0f", "a")
    r.kv("activity multiple for 4 % in one year", t_d / 365.25, ".0f")
    r.kv("= Co-60 on the bed would then be", A["Co-60"] * t_d / 365.25 / 1e9, ".0f", "GBq")
    r.save(c.out("l_h_resin"))
    return dict(tot=tot, P=P, dose=E_tot / mass, mol_year=mol_year, t_d=t_d, A=A, t_rep=t_rep_d)


def evap():
    r = Report()
    r.line("Lesson h2: evaporation of the pool surface and the chemistry (Chapter 48 code)")
    r.line("T C   E m3/d   k_E = E/V 1/d   H-3 A_ss  (register V)")
    lamT = c.lam_of("H-3")
    V = c.V_REG
    rows = {}
    xD = c.X_D
    n_H = 2.0 * c.NA / (2.0 * c.M_H + c.M_O)
    sig = c.xs_b("H-2", "sigma_a") * 1e-24 * c.west()
    f = m.core_fraction(c.Q_LOOP, c.H_ACTIVE_M / c.V_CHANNEL, V)
    Nd = m.tritium_atoms_per_s(xD, n_H, sig, c.PHI_TH * f, V * 1e6)
    for T in (30.0, 38.0, 45.0, 55.0):
        E = c.evaporation_m3_d(T)
        kE = E / V / 86400.0
        A = lamT * Nd / (lamT + kE)
        rows[T] = dict(E=E, kE=kE, A=A)
        r.line(f"{T:4.0f}  {E:7.4f}  {E / V:13.3e}  {A:.3e}")
    r.line()
    E = rows[38.0]["E"]
    r.kv("level fall at 38 C", E / c.A_SURF * 1e3, ".2f", "mm/d")
    r.kv("make-up water (replaces the evaporation)", E, ".4f", "m3/d")
    c_mk_eq_m3 = c.MK["makeup_uS_cm"] * 1e-6 / c.MK["lam_mean_S_cm2_eq"] * 1e6
    r.kv("ions in 1 uS/cm make-up (kappa/lambda)", c_mk_eq_m3, ".5f", "eq/m3")
    r.kv("ions brought per day", E * c_mk_eq_m3, ".5f", "eq/d")
    r.line()
    r.line("no bed: the ions only accumulate (linear in time)")
    for d in (30, 365):
        dc = E * c_mk_eq_m3 * d / V
        kap = dc * 1e-3 * 1e-3 * c.MK["lam_mean_S_cm2_eq"] * 1e6
        r.line(f"  after {d:4d} d: +{dc:.4e} eq/m3  -> +{kap:.4f} uS/cm")
    r.line("  (plus the concentrating effect of the lost water, below)")
    r.line()
    r.line("with the bed: steady ion level from the make-up alone")
    Qd = Q_P * 24.0
    c_ss = E * c_mk_eq_m3 / (ETA * Qd)
    r.kv("steady c = E c_mk / (eta Q)", c_ss, ".4e", "eq/m3")
    r.kv("as conductivity", c_ss * 1e-3 * 1e-3 * c.MK["lam_mean_S_cm2_eq"] * 1e6, ".5f", "uS/cm")
    r.kv("ratio to the make-up water itself", c_ss / c_mk_eq_m3, ".4f")
    r.line()
    r.line("the water lost leaves its ions behind (no make-up, no bed), c0 = 1")
    for d in (1, 10, 100):
        r.line(f"  after {d:3d} d: c/c0 = {m.concentration_by_evaporation(1.0, V, E, d):.5f}")
    r.line()
    r.line("the tower analogy, only as a ratio: cycles of concentration of the POOL")
    r.kv("  E / (eta Q)", E / (ETA * Qd), ".5f")
    r.line("  (< 1: the bed holds the ion level; Chapter 49 treats the tower)")
    r.save(c.out("l_h_evap"))
    return dict(rows=rows, E=E, c_ss=c_ss)


if __name__ == "__main__":
    resin()
    evap()
