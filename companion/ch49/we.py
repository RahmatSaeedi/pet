r"""Chapter 49 worked examples (WE 49-1 ... 49-6).
Each writes expected/weN.txt.  The numbers printed here CHECK the hand
calculations in the chapter; they do not replace them."""
from __future__ import annotations

import math

import common as c
import model as m
import s49_d
import s49_e
import s49_f
import s49_g
from homayoun.report import Report

A = c.AIR


def out(name):
    return f"companion/ch49/expected/{name}.txt"


# [start: solve1]
def we1(save=False):
    P = (c.ch48("balance.loop_mass_flow") * c.CP_PRIM
         * c.ch48("balance.loop_temperature_rise"))
    rows = []
    for Qm3h in (900.0, 1200.0, 1800.0):
        mm = c.water(c.T_SEC_IN, "rho") * Qm3h / 3600.0
        R = P / (mm * c.CW_SEC)
        rows.append([Qm3h, mm, R, c.T_SEC_IN + R])
    hfg = A.latent(c.T_SEC_IN + c.RANGE / 2)
    E = P / hfg
    res = {"P": P, "rows": rows, "hfg": hfg, "E": E,
           "E_m3h": E * 3600 / c.water(c.T_SEC_IN, "rho")}
    if save:
        r = Report()
        r.kv("duty from the Chapter 48 keys", P / 1e6, ".5f", "MW")
        r.table(["flow m3/h", "m kg/s", "range K", "hot water C"], rows,
                [".0f", ".2f", ".4f", ".3f"])
        r.kv("latent heat at 33.605 C", hfg / 1e3, ".2f", "kJ/kg")
        r.kv("E if all heat is latent", E, ".4f", "kg/s")
        r.kv("E", res["E_m3h"], ".3f", "m3/h")
        r.save(out("we1"))
    return res
# [end: solve1]


# [start: solve2]
def we2(save=False):
    Tdb, rh = 30.0, 0.40
    ps = c.psat(Tdb)
    pv = rh * ps
    w = A.eps * pv / (A.P - pv)
    h = A.h(Tdb, w)
    trials = []
    for Ts in (18.0, 19.0, 20.0, 21.0):
        ws = A.w_sat(Ts)
        F = A.h(Ts, ws) - (ws - w) * 4180.0 * Ts - h
        trials.append([Ts, c.psat(Ts), ws, F])
    wb = A.wetbulb(Tdb, w)
    res = {"ps": ps, "pv": pv, "w": w, "h": h, "trials": trials, "wb": wb}
    if save:
        r = Report()
        r.kv("p_s(30 C)", ps, ".1f", "Pa")
        r.kv("p_v = 0.40 p_s", pv, ".1f", "Pa")
        r.kv("w = 0.62196 pv/(P - pv)", w, ".6f", "kg/kg")
        r.kv("h of the air", h / 1e3, ".3f", "kJ/kg")
        r.table(["Ts C", "p_s(Ts) Pa", "w_sat(Ts)", "residual J/kg"], trials,
                [".1f", ".1f", ".6f", ".1f"])
        r.kv("wet-bulb by bisection", wb, ".4f", "degC")
        r.kv("wet depression Tdb - Twb", Tdb - wb, ".3f", "K")
        r.save(out("we2"))
    return res
# [end: solve2]


# [start: solve3]
def we3(save=False):
    """A smaller tower: hot 35, cold 29, wet-bulb 24, dry-bulb 32, L/G=1.2."""
    Th, Tc, Twb, Tdb, LG = 35.0, 29.0, 24.0, 32.0, 1.2
    cw = c.water(32.0, "cp")
    w = c.w_for_wetbulb(Twb, Tdb)
    h_in = A.h(Tdb, w)
    R = Th - Tc
    rows = []
    for f in m.STATIONS4:
        T = Tc + f * R
        hl = h_in + LG * cw * (T - Tc)
        hs = A.h_sat(T)
        rows.append([T, hl / 1e3, hs / 1e3, (hs - hl) / 1e3])
    cheb = m.merkel_demand(Th, Tc, h_in, LG, cw, A.h_sat, four_station=True)
    simp = m.merkel_demand(Th, Tc, h_in, LG, cw, A.h_sat, n=200)
    h_out = h_in + LG * cw * R
    res = {"w": w, "h_in": h_in, "cw": cw, "rows": rows, "cheb": cheb,
           "simp": simp, "h_out": h_out,
           "LGmax": m.max_LG(Th, Tc, h_in, cw, A.h_sat)[0]}
    if save:
        r = Report()
        r.kv("c_w", cw, ".1f", "J/(kg K)")
        r.kv("w of the air", w, ".6f", "kg/kg")
        r.kv("h_in", h_in / 1e3, ".3f", "kJ/kg")
        r.kv("h_out = h_in + (L/G) c_w R", h_out / 1e3, ".3f", "kJ/kg")
        r.table(["T C", "h_air", "h_sat", "h_sat - h"], rows,
                [".3f", ".3f", ".3f", ".3f"])
        r.kv("KaV/L, four stations", cheb, ".5f", "")
        r.kv("KaV/L, Simpson 200 panels", simp, ".5f", "")
        r.kv("largest L/G before the pinch", res["LGmax"], ".3f", "")
        r.save(out("we3"))
    return res
# [end: solve3]


# [start: solve4]
def we4(save=False):
    Twb = 27.0
    Tdb = Twb + (c.TDB - c.TWB)
    cf = s49_d.sizing()["c_fill"]
    w = c.w_for_wetbulb(Twb, Tdb)
    h_in = A.h(Tdb, w)
    Tc = m.cold_water(c.RANGE, h_in, 1.0, c.CW_SEC, A.h_sat, cf,
                      Twb + 0.02, Twb + 60.0)
    rows = []
    for T_try in (32.0, 33.0, 34.0):
        d = m.merkel_demand(T_try + c.RANGE, T_try, h_in, 1.0, c.CW_SEC,
                            A.h_sat, four_station=True)
        rows.append([T_try, d, d - cf])
    res = {"cf": cf, "h_in": h_in, "Tc": Tc, "app": Tc - Twb, "rows": rows,
           "ua": s49_e.ua_ratio(Tc)}
    if save:
        r = Report()
        r.kv("fill coefficient c (sized at 22 C)", cf, ".5f", "")
        r.kv("h_in at wet-bulb 27 C", h_in / 1e3, ".3f", "kJ/kg")
        r.table(["trial Tc", "demand", "demand - c"], rows,
                [".1f", ".5f", ".5f"])
        r.kv("cold water (bisection)", Tc, ".4f", "degC")
        r.kv("approach", Tc - Twb, ".4f", "K")
        r.kv("UA/UA48 for that cold water", res["ua"], ".4f", "")
        r.save(out("we4"))
    return res
# [end: solve4]


# [start: solve5]
def we5(save=False):
    Tdb = 24.0
    Twb = Tdb - (c.TDB - c.TWB)
    w = c.w_for_wetbulb(Twb, Tdb)
    h_in = A.h(Tdb, w)
    dem = m.merkel_demand(c.T_SEC_IN + c.RANGE, c.T_SEC_IN, h_in, 1.0,
                          c.CW_SEC, A.h_sat, n=200)
    Cw = c.M_SEC * c.CW_SEC
    k = 3.0
    d = s49_f.dry_rating(Tdb, k)
    res = {"Twb": Twb, "dem": dem, "KaV": dem * c.M_SEC, "Cw": Cw, "d": d,
           "ratio": d["UAcp"] / (dem * c.M_SEC)}
    if save:
        r = Report()
        r.kv("wet-bulb of the pair", Twb, ".1f", "degC")
        r.kv("wet: KaV/L needed", dem, ".5f", "")
        r.kv("wet: KaV = (KaV/L) L", res["KaV"], ".2f", "kg/s")
        r.kv("dry: C_air (k = 3)", d["Ca"] / 1e6, ".4f", "MW/K")
        r.kv("dry: C_water", Cw / 1e6, ".4f", "MW/K")
        r.kv("dry: C_r", d["Cr"], ".4f", "")
        r.kv("dry: effectiveness", d["eps"], ".5f", "")
        r.kv("dry: NTU (counterflow)", d["NTU"], ".4f", "")
        r.kv("dry: UA/c_p", d["UAcp"], ".1f", "kg/s")
        r.kv("ratio dry/wet conductance", res["ratio"], ".2f", "")
        r.save(out("we5"))
    return res
# [end: solve5]


# [start: solve6]
def we6(save=False):
    E, Dd = s49_g.water()["E"], s49_g.water()["D"]
    rows = []
    for C in (3.0, 6.0):
        b = m.cycles_balance(E, Dd, C)
        rows.append([C, b["B"], b["M"], b["B"] / E,
                     c.WAT["c_makeup_mg_L"] * C])
    res = {"E": E, "D": Dd, "rows": rows,
           "saving_3_to_6": (rows[0][2] - rows[1][2]) / rows[0][2]}
    if save:
        r = Report()
        r.kv("E", E, ".4f", "kg/s")
        r.kv("D", Dd, ".5f", "kg/s")
        r.table(["C", "B kg/s", "M kg/s", "B/E", "c mg/L"], rows,
                [".1f", ".4f", ".4f", ".4f", ".0f"])
        r.kv("make-up saved going C = 3 -> 6", res["saving_3_to_6"] * 100,
             ".2f", "%")
        r.save(out("we6"))
    return res
# [end: solve6]


if __name__ == "__main__":
    for f in (we1, we2, we3, we4, we5, we6):
        f(True)
    print("we: ok")
