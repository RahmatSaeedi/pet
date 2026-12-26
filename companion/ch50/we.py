r"""Worked examples WE 50-1 ... 50-6: a small training pool (A-994), every number computed
here and re-derived by hand in the chapter text.  Outputs expected/weN.txt."""
from __future__ import annotations

import math

import common as c
from common import m, Report
import l_d, l_f

W = c.r("we_pool")
V, A, T = W["V_m3"], W["A_m2"], W["T_C"]
Q_P, ETA = W["Q_p_m3_h"], W["eta"]
YEAR_D = 365.25


def we1():
    r = Report()
    r.line("WE 50-1: clean-up time of the training pool")
    k = ETA * Q_P / V
    r.kv("removal rate eta Q/V", k, ".5f", "1/h")
    r.kv("time constant", 1 / k, ".1f", "h")
    r.kv("time to one twentieth", math.log(20) / k, ".0f", "h")
    r.kv("  in days", math.log(20) / k / 24, ".2f", "d")
    r.kv("flow for one twentieth in 48 h", math.log(20) * V / (ETA * 48), ".2f", "m3/h")
    r.save(c.out("we1"))
    return k


def we2():
    r = Report()
    r.line("WE 50-2: resin bed, capacity and life")
    cap = W["kappa_eq_L"] * W["V_bed_L"]
    ebct = W["V_bed_L"] / (Q_P * 1000) * 3600
    u = m.mtz_utilisation(W["t_mt_s"], ebct)
    r.kv("capacity", cap, ".1f", "eq")
    r.kv("empty-bed contact time", ebct, ".1f", "s")
    r.kv("used at breakthrough", u, ".4f")
    r.kv("life", u * cap / W["load_eq_d"], ".0f", "d")
    e2 = ebct / 2
    u2 = m.mtz_utilisation(W["t_mt_s"], e2)
    r.kv("double flow: contact time, used, life", f"{e2:.1f} s, {u2:.4f}, {u2 * cap / W['load_eq_d']:.0f} d")
    r.save(c.out("we2"))


def we3():
    r = Report()
    r.line("WE 50-3: Co-60 from a steel source")
    co = W["steel_g_d"] * W["Co_frac"]
    atoms = co / 86400 / c.M_CO * c.NA
    k = ETA * Q_P / 3600 / V
    N = atoms / k
    f = W["V_core_m3"] / V
    R = c.xs("Co-59") * W["phi"] * f
    lam = c.lam_of("Co-60")
    Nd = N * R
    Act = lam * Nd / (lam + k)
    r.kv("Co per day", co * 1e3, ".2f", "mg/d")
    r.kv("Co atoms entering", atoms, ".3e", "1/s")
    r.kv("removal k", k, ".3e", "1/s")
    r.kv("Co-59 atoms in the water", N, ".3e")
    r.kv("core share", f, ".2e")
    r.kv("capture rate per atom", R, ".3e", "1/s")
    r.kv("Co-60 made", Nd, ".3e", "1/s")
    r.kv("lambda / (lambda + k)", lam / (lam + k), ".3e")
    r.kv("steady activity", Act, ".1f", "Bq")
    r.kv("concentration", Act / V, ".3f", "Bq/m3")
    r.kv("captured by the resin per year", Act * k * YEAR_D * 86400 / 1e6, ".4f", "MBq/a")
    r.save(c.out("we3"))


def we4():
    r = Report()
    r.line("WE 50-4: evaporation, make-up and ions")
    E = W["E_mm_d"] * 1e-3 * A
    cm = W["kappa_mk"] / W["lam_mk"]                      # eq/m3  (uS/cm)/(S cm2/eq)
    r.kv("evaporation", E, ".3f", "m3/d")
    r.kv("ions in the make-up", cm, ".4f", "eq/m3")
    r.kv("ions per day", E * cm, ".5f", "eq/d")
    r.kv("no loop: added in 100 d", 100 * E * cm / V, ".4f", "eq/m3")
    r.kv("  conductivity rise", 100 * E * cm / V * W["lam_mk"], ".2f", "uS/cm")
    css = E * cm / (ETA * Q_P * 24)
    r.kv("with the loop: steady rise", css * W["lam_mk"], ".4f", "uS/cm")
    r.kv("share of the 0.03 eq/d load", E * cm / W["load_eq_d"], ".3f")
    r.save(c.out("we4"))


def we5():
    r = Report()
    r.line("WE 50-5: one corrosion current, three consequences")
    I = W["j_uA_cm2"] * 1e-6 * W["A_al_m2"] * 1e4
    eq = I / c.F * 86400
    g = eq / 3 * c.M_AL
    r.kv("current", I * 1e3, ".2f", "mA")
    r.kv("equivalents per day", eq, ".5f", "eq/d")
    r.kv("aluminium per day", g, ".4f", "g/d")
    r.kv("penetration", g * YEAR_D / c.RHO_AL / (W["A_al_m2"] * 1e4) * 1e4, ".3f", "um/a")
    r.kv("share of the 0.03 eq/d load", eq / W["load_eq_d"], ".3f")
    ox = eq / 3 * l_f.M_BOE
    r.kv("hydroxide-oxide formed", ox, ".4f", "g/d")
    r.kv("released as grains (30 %)", ox * (1 - l_f.RET), ".4f", "g/d")
    r.save(c.out("we5"))


def we6():
    r = Report()
    r.line("WE 50-6: cation bed alone against a mixed bed, one resin")
    K, y, C0 = W["K"], W["y"], W["C0"]
    g = y / (1 - y) / K
    a = g * C0 / (1 + g)                                   # c_H = C0 - c_Na in the cation bed
    b = g * 10 ** (-m.neutral_pH(c.pkw(25.0)))
    r.kv("y/((1-y)K)", g, ".5f")
    for nm, L, H in (("cation bed alone", a, C0 - a), ("mixed bed", b, 10 ** (-m.neutral_pH(c.pkw(25.0))))):
        r.kv(f"{nm}: Na+ left", L * 1e6, ".5f", "umol/L")
        r.kv(f"{nm}: pH", -math.log10(H), ".2f")
    r.kv("ratio", a / b, ".0f")
    L = c.LAM
    r.kv("conductivity in", C0 * (L["Na"] + L["Cl"]) * 1e3, ".1f", "uS/cm")
    r.kv("after the cation bed", ((C0 - a) * L["H"] + a * L["Na"] + C0 * L["Cl"]) * 1e3, ".1f", "uS/cm")
    r.kv("after the mixed bed (pure water)", 10 ** (-0.5 * c.pkw(25.0)) * (L["H"] + L["OH"]) * 1e3, ".3f", "uS/cm")
    r.save(c.out("we6"))


if __name__ == "__main__":
    we1(); we2(); we3(); we4(); we5(); we6()
