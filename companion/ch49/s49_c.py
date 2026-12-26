r"""Lessons c (why and psychrometrics): the heat chain, the secondary balance, moist air."""
from __future__ import annotations

import common as c
import model as m
from homayoun.report import Report, ROOT


def out(name):
    return f"companion/ch49/expected/{name}.txt"


# [start: balance]
def balance(save=False):
    """Duty rebuilt from the Chapter 48 hand-over keys, then the secondary stream."""
    P = c.Q_DUTY
    dT_sec = P / (c.M_SEC * c.CW_SEC)
    res = {"P": P, "dT_sec": dT_sec, "Th": c.T_SEC_IN + dT_sec, "m_sec": c.M_SEC,
           "C_sec": c.M_SEC * c.CW_SEC, "evap_all_latent": P / c.AIR.latent(c.T_SEC_IN + dT_sec / 2)}
    # the exchanger's own view: primary hot-in, hot-out, and the LMTD from Chapter 48's function
    Thi = c.T_HOT_IN + c.ch48("balance.loop_temperature_rise")
    Tho = c.T_HOT_IN
    lm = c.m48.lmtd_counter(Thi, Tho, c.T_SEC_IN, res["Th"])
    res["lmtd"] = lm
    res["UA_rebuilt"] = P / lm
    res["UA_ch48"] = c.ch48("exchanger.UA_required")
    if save:
        r = Report()
        r.line("Chapter 49, lesson c: the heat to reject, rebuilt from Chapter 48 keys")
        r.kv("loop mass flow (key)", c.ch48("balance.loop_mass_flow"), ".3f", "kg/s")
        r.kv("loop rise (key)", c.ch48("balance.loop_temperature_rise"), ".4f", "K")
        r.kv("cp of water, NIST", c.CP_PRIM, ".2f", "J/(kg K)")
        r.kv("duty = m cp dT", P / 1e6, ".5f", "MW")
        r.line()
        r.kv("secondary inlet (from tower)", c.T_SEC_IN, ".2f", "degC")
        r.kv("secondary flow", c.Q_SEC_M3H, ".1f", "m3/h")
        r.kv("secondary mass flow", c.M_SEC, ".3f", "kg/s")
        r.kv("secondary cp", c.CW_SEC, ".2f", "J/(kg K)")
        r.kv("RANGE = duty/(m cp)", dT_sec, ".4f", "K")
        r.kv("hot water to tower", res["Th"], ".4f", "degC")
        r.kv("latent-only evaporation", res["evap_all_latent"], ".4f", "kg/s")
        r.line()
        r.kv("primary hot in / out", f"{Thi:.3f} / {Tho:.3f}", "", "degC")
        r.kv("counterflow LMTD", lm, ".4f", "K")
        r.kv("UA = duty/LMTD", res["UA_rebuilt"], ".1f", "W/K")
        r.kv("UA published by Chapter 48", res["UA_ch48"], ".1f", "W/K")
        r.save(out("l_c_balance"))
    return res
# [end: balance]


def psychro(save=False):
    A = c.AIR
    res = {}
    rows = []
    for T in (0.01, 10, 22, 30, 32, 40):
        rows.append([T, c.psat(T), A.latent(T) / 1e3, A.w_sat(T)])
    # the one table of the book that can test the latent heat: water22 near 100 degC
    S = c.data.reg("water22.nist_saturation")
    T100 = S["T_C"][2]
    hfg_tab = (S["h_v"][2] - S["h_l"][2]) * 1e3
    res["hfg_100_cc"], res["hfg_100_tab"] = A.latent(T100), hfg_tab
    res["h0"] = A.h0
    # the design air
    w = c.w_for_wetbulb(c.TWB, c.TDB)
    res.update(w=w, rh=A.rh_from_w(c.TDB, w), h=A.h(c.TDB, w), wb=A.wetbulb(c.TDB, w))
    # psychrometer-equation form: p_s(Tw) - p_v = A P (T - Tw);   A chosen to match the thermodynamic wet-bulb at the design pair
    pv = A.P * w / (A.eps + w)
    Tw = res["wb"]
    A_gamma = (c.psat(Tw) - pv) / (A.P * (c.TDB - Tw))
    res["A_gamma"] = A_gamma
    # a second pair: does the SAME gamma still give the thermodynamic wet-bulb at another pair?
    w2 = A.w_from_rh(20.0, 0.30)
    res["wb2_thermo"] = A.wetbulb(20.0, w2)
    res["wb2_gamma"] = A.wetbulb_gamma(20.0, w2, A_gamma)
    # pressure sensitivity: the same dry-bulb and relative humidity at a lower pressure
    res["rh_design"] = res["rh"]
    A90 = m.Air(c.psat, 90e3, c.RV, c.M_AIR, c.M_W, c.CPA, c.AIRP["cp_vapour_J_kgK"])
    w90 = A90.w_from_rh(c.TDB, res["rh"])
    res["wb_90kPa_same_rh"] = A90.wetbulb(c.TDB, w90)
    res["w_90"] = w90
    if save:
        r = Report()
        r.line("Chapter 49, lesson c2: moist air from the book's own saturation law")
        r.kv("R = N_A k_B e", c.R_UNIV, ".6f", "J/(mol K)")
        r.kv("R_v = R/M_water", c.RV, ".3f", "J/(kg K)")
        r.kv("eps = M_w/M_air", A.eps, ".5f", "")
        r.line()
        r.table(["T degC", "p_s Pa", "h_fg kJ/kg", "w_sat"], rows, [".2f", ".1f", ".2f", ".5f"])
        r.line()
        r.kv("h_fg(100 degC) from p_s(T)", res["hfg_100_cc"] / 1e3, ".2f", "kJ/kg")
        r.kv("h_fg(99.73) NIST table", res["hfg_100_tab"] / 1e3, ".2f", "kJ/kg")
        r.kv("difference, base = table", (res["hfg_100_cc"] / res["hfg_100_tab"] - 1) * 100, ".2f", "%")
        r.kv("latent heat at 0.01 degC", A.h0 / 1e3, ".2f", "kJ/kg")
        r.line()
        r.line(f"design air: dry-bulb {c.TDB:.1f} C, wet-bulb {c.TWB:.1f} C (assumed, A-960)")
        r.kv("humidity ratio w", w, ".5f", "kg/kg")
        r.kv("relative humidity", res["rh"] * 100, ".2f", "%")
        r.kv("enthalpy h_in", res["h"] / 1e3, ".3f", "kJ/kg dry air")
        r.kv("wet-bulb recovered", res["wb"], ".4f", "degC")
        r.line()
        r.kv("gamma-form coefficient A", A_gamma, ".6f", "1/K")
        r.kv("20 C/30 %: thermo wet-bulb", res["wb2_thermo"], ".4f", "degC")
        r.kv("20 C/30 %: gamma wet-bulb", res["wb2_gamma"], ".4f", "degC")
        r.kv("same dry-bulb/RH at 90 kPa", res["wb_90kPa_same_rh"], ".4f", "degC")
        r.save(out("l_c_psychro"))
    return res


if __name__ == "__main__":
    balance(True)
    psychro(True)
    print("l_c: ok")
