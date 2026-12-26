r"""Lessons c: ions and pH (c), conductivity as a sum over ions (c2) and the two
instruments (c3).  Outputs expected/l_c_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report

DH = c.WI["dH_kJ_mol"] * 1e3


# [start: ion]
def ion():
    r = Report()
    r.line("Lesson c: the ionic product of water against temperature (IAPWS R11-24)")
    r.line("T, C    pKw   neutral pH    [H+] mol/L   van't Hoff pKw")
    out = {}
    p25 = c.pkw(25.0)
    for T in (0.0, 25.0, 38.0, 50.0, 100.0):
        p = c.pkw(T)
        n = m.neutral_pH(p)
        r.line(f"{T:5.0f}  {p:6.3f}  {n:9.3f}    {10 ** (-n):.3e}   {m.pkw(T, p25, DH, c.R_GAS):7.3f}")
        out[T] = (p, n)
    r.line()
    n_w = c.NA * 1000.0 / (2 * c.M_H + c.M_O)
    r.kv("water molecules in one litre", n_w, ".3e")
    r.kv("H+ ions in one litre of pure water, 25 C", 10 ** (-out[25.0][1]) * c.NA, ".3e")
    r.kv("molecules per H+ ion", n_w / (10 ** (-out[25.0][1]) * c.NA), ".3e")
    h = 1.0e-5
    r.kv("1e-5 mol/L strong acid at 38 C: pH", m.ph_of(h), ".3f")
    r.kv("  [OH-] there", 10 ** (-out[38.0][0]) / h, ".3e", "mol/L")
    r.save(c.out("l_c_ion"))
    return out
# [end: ion]


def cond():
    r = Report()
    r.line("Lesson c2: conductivity as a sum over ions (Kohlrausch)")
    out = {}
    for T in (25.0, c.T_POOL):
        L = c.lam_table(T)
        r.line(f"--- {T:.0f} C")
        r.line("  lambda S cm2/eq: " + "  ".join(f"{k} {v:.1f}" for k, v in L.items()))
        cw = 10 ** (-0.5 * c.pkw(T))
        k0 = (L["H"] + L["OH"]) * cw * 1e-3
        kh, ka = c.co2_const(T)
        co2, h, pH, hco3, oh = c.co2_water(T)
        kap = m.kappa_S_cm({"H": h, "HCO3": hco3, "OH": oh}, L)
        r.kv("  pure water", k0 * 1e6, ".4f", "uS/cm")
        r.kv("  K_H, Ka1", f"{kh:.4e} mol/(L atm), {ka:.4e} mol/L")
        r.kv("  dissolved CO2", co2, ".3e", "mol/L")
        r.kv("  [H+], [HCO3-], [OH-]", f"{h:.3e}, {hco3:.3e}, {oh:.2e}", "", "mol/L")
        r.kv("  share of CO2 that ionised", hco3 / co2, ".3f")
        r.kv("  pH", pH, ".3f")
        r.kv("  conductivity", kap * 1e6, ".4f", "uS/cm")
        r.kv("    of which H+", L["H"] * h * 1e3, ".4f", "uS/cm")
        r.kv("    of which HCO3-", L["HCO3"] * hco3 * 1e3, ".4f", "uS/cm")
        salt = c.PIT["Cl_bulk_ueq_L"] * 1e-6
        k2 = kap + (L["Na"] + L["Cl"]) * salt * 1e-3
        r.kv("  with 0.5 ueq/L of NaCl", k2 * 1e6, ".4f", "uS/cm")
        out[T] = dict(k0=k0, pH=pH, kap=kap, kap2=k2, co2=co2, h=h, hco3=hco3, oh=oh)
    r.kv("chloride of 0.5 ueq/L", c.PIT["Cl_bulk_ueq_L"] * c.IC["M_Cl_g_mol"], ".2f", "ug/L")
    k38 = out[c.T_POOL]["kap"]
    r.kv("pool water read at 38 C, referred to 25 C (2 %/K)",
         m.temperature_compensated(k38, c.T_POOL, c.IC["temp_coeff_per_K"]) * 1e6, ".4f", "uS/cm")
    r.line()
    r.line("how much of one salt or acid gives 1 uS/cm more, 25 C, in ueq/L and ug/L")
    L = c.LAM
    for nm, lam, M in (("NaCl", L["Na"] + L["Cl"], c.IC["M_Na_g_mol"] + c.IC["M_Cl_g_mol"]),
                       ("HCl", L["H"] + L["Cl"], c.M_H + c.IC["M_Cl_g_mol"])):
        ceq = 1.0 / lam * 1e3
        r.line(f"  {nm}: {ceq:6.2f} ueq/L  {ceq * M:7.1f} ug/L")
    r.save(c.out("l_c_cond"))
    b = out[25.0]
    return dict(k0=b["k0"], pH=b["pH"], kap_co2=b["kap"], kap2=b["kap2"], co2=b["co2"], h=b["h"],
                hco3=b["hco3"], T=out)


def meas():
    r = Report()
    r.line("Lesson c3: the Nernst slope and the conductivity cell")
    for T in (0.0, 25.0, 38.0, 50.0):
        r.kv(f"slope RT ln10/F at {T:.0f} C", m.nernst_slope_mV(T, c.R_GAS, c.F), ".3f", "mV/pH")
    s25, s38 = m.nernst_slope_mV(25.0, c.R_GAS, c.F), m.nernst_slope_mV(38.0, c.R_GAS, c.F)
    r.line()
    r.line("one-point calibration at pH 7.00; true slope at 38 C, meter assumes 25 C")
    r.line("true pH   pH shown   error")
    errs = {}
    for p in (7.0, 6.0, 5.6, 5.0, 4.0):
        e = m.ph_error_from_slope(p, 7.0, s38, s25)
        errs[p] = e
        r.line(f"{p:7.2f}  {p + e:9.3f}  {e:+7.3f}")
    r.line()
    r.line("cell constant K = L/A: kappa = K G")
    for K in (0.1, 1.0, 10.0):
        for kap_uS in (1.0, 100.0):
            G = kap_uS * 1e-6 / K
            r.line(f"K {K:5.1f} /cm  kappa {kap_uS:6.1f} uS/cm  G {G:.2e} S  R {1.0 / G:.2e} ohm")
    r.save(c.out("l_c_meas"))
    return dict(s25=s25, s38=s38, errs=errs)


if __name__ == "__main__":
    ion()
    cond()
    meas()
