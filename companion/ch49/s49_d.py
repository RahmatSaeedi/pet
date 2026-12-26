r"""Lessons d (Merkel): the tower characteristic, approach and range, the price of the assumptions."""
from __future__ import annotations

import common as c
import model as m
from homayoun.report import Report

A = c.AIR


def out(name):
    return f"companion/ch49/expected/{name}.txt"


def design_air():
    w = c.w_for_wetbulb(c.TWB, c.TDB)
    return w, A.h(c.TDB, w)


# [start: merkel]
@c.memo
def merkel(save=False):
    """Tower characteristic for the base tower: four tower-practice stations against Simpson."""
    w, h_in = design_air()
    Th, Tc, LG, cw = c.T_HOT_WATER, c.T_SEC_IN, 1.0, c.CW_SEC
    R = Th - Tc
    rows = []
    for f in m.STATIONS4:
        T = Tc + f * R
        hl = h_in + LG * cw * (T - Tc)
        hs = A.h_sat(T)
        rows.append([T, hl / 1e3, hs / 1e3, (hs - hl) / 1e3, 1e3 / (hs - hl)])
    cheb = m.merkel_demand(Th, Tc, h_in, LG, cw, A.h_sat, four_station=True)
    simp = {n: m.merkel_demand(Th, Tc, h_in, LG, cw, A.h_sat, n=n) for n in (2, 4, 8, 16, 200)}
    LGmax, Tpinch = m.max_LG(Th, Tc, h_in, cw, A.h_sat)
    h_out = h_in + LG * cw * R
    res = {"cheb": cheb, "simpson": simp, "LGmax": LGmax, "Tpinch": Tpinch, "h_in": h_in, "h_out": h_out,
           "R": R, "rows": rows, "T_air_out": A.T_from_h(h_out, A.w_sat(Th) if False else w)}
    # the air leaves nearly saturated; its temperature from h and the (unknown) w is not needed here
    if save:
        r = Report()
        r.line("Chapter 49, lesson d2: the Merkel integral by hand-sized pieces")
        r.kv("hot water, cold water", f"{Th:.3f}, {Tc:.3f}", "", "degC")
        r.kv("range R", R, ".4f", "K")
        r.kv("c_w", cw, ".1f", "J/(kg K)")
        r.kv("L/G (mass of water per mass of dry air)", LG, ".2f", "")
        r.kv("air in: h_in", h_in / 1e3, ".3f", "kJ/kg")
        r.kv("air out by balance: h_out", h_out / 1e3, ".3f", "kJ/kg")
        r.line()
        r.line("four tower-practice stations (fractions 0.1 0.4 0.6 0.9 of the range)")
        r.table(["T degC", "h_air", "h_sat", "h_sat-h", "1/dh"], rows, [".3f", ".3f", ".3f", ".3f", ".4f"])
        r.line("(h in kJ/kg dry air; 1/dh = 1/(h_sat - h) in kg/kJ)")
        r.line()
        r.kv("four-station KaV/L", cheb, ".6f", "")
        for n, v in simp.items():
            r.kv(f"Simpson, {n} panels", v, ".6f", "")
        r.kv("(4-station - Simpson200)/Simpson200", (cheb / simp[200] - 1) * 100, ".4f", "%")
        r.line()
        r.kv("largest L/G before the pinch", LGmax, ".4f", "")
        r.kv("pinch at T", Tpinch, ".3f", "degC")
        r.save(out("l_d_merkel"))
    return res
# [end: merkel]


# [start: sizing]
@c.memo
def sizing(save=False):
    """Sizing the tower at the design wet-bulb, then the supply and demand curves."""
    w, h_in = design_air()
    Th, Tc, cw = c.T_HOT_WATER, c.T_SEC_IN, c.CW_SEC
    R = Th - Tc
    n = c.FILL["n_fill"]
    c_fill = m.merkel_demand(Th, Tc, h_in, 1.0, cw, A.h_sat, n=200)
    rows = []
    for LG in (0.6, 0.8, 1.0, 1.2, 1.5, 2.0):
        sup = m.fill_supply(c_fill, LG, n)
        dem30 = m.merkel_demand(Th, Tc, h_in, LG, cw, A.h_sat, n=200)
        Tcw = m.cold_water(R, h_in, LG, cw, A.h_sat, sup, c.TWB + 0.02, c.TWB + 60.0)
        rows.append([LG, sup, dem30, Tcw, Tcw - c.TWB])
    # the secondary-flow trade: range = duty/(m cp) for several flows, same cold water 30 C
    flows = []
    for f in (0.5, 0.75, 1.0, 1.5, 2.0):
        mm = c.M_SEC * f
        Rf = c.Q_DUTY / (mm * cw)
        dem = m.merkel_demand(Tc + Rf, Tc, h_in, mm / c.M_SEC, cw, A.h_sat, n=200)   # fixed air: L/G follows the water
        flows.append([f * c.Q_SEC_M3H, Rf, dem, dem * mm / (c.M_SEC / 1.0)])
    G = c.M_SEC / 1.0
    res = {"c_fill": c_fill, "n_fill": n, "rows": rows, "flows": flows, "G": G,
           "approach_design": Tc - c.TWB, "range": R, "KaV_kg_s": c_fill * c.M_SEC}
    if save:
        r = Report()
        r.line("Chapter 49, lesson d3: sizing at the design wet-bulb, then L/G")
        r.kv("design wet-bulb, dry-bulb", f"{c.TWB:.1f}, {c.TDB:.1f}", "", "degC")
        r.kv("range", R, ".4f", "K")
        r.kv("approach = 30 - wet-bulb", Tc - c.TWB, ".3f", "K")
        r.kv("demand at L/G = 1  ->  c", c_fill, ".6f", "")
        r.kv("exponent n (assumed A-962)", n, ".2f", "")
        r.kv("air mass flow G = L/(L/G)", G, ".2f", "kg/s")
        r.kv("KaV = c L (mass-transfer conductance)", res["KaV_kg_s"], ".2f", "kg/s")
        r.line()
        r.line("fixed tower: supply c (L/G)^-n against demand to hold 30 C")
        r.table(["L/G", "supply", "demand@30C", "cold water", "approach"], rows, [".2f", ".4f", ".4f", ".3f", ".3f"])
        r.line()
        r.line("secondary flow trade (same duty, cold water 30 C, air fixed)")
        r.table(["flow m3/h", "range K", "KaV/L need", "KaV/G"], flows, [".0f", ".3f", ".4f", ".4f"])
        r.save(out("l_d_sizing"))
    return res
# [end: sizing]


def run_duty(T, w, G=None, Q=None, cf=1.0, Lef=1.0, steps=50):
    """The tower in the marching model with the DUTY held: hot minus cold = Q/(L c_w), make-up
    arriving at the cold-water temperature.  G is dry air (default L/G = 1)."""
    G = G or c.M_SEC / c.FILL["LG_design"]
    Rg = (Q or c.Q_DUTY) / (c.M_SEC * c.CW_SEC)
    LG = c.M_SEC / G
    Ntu = m.fill_supply(sizing()["c_fill"] * cf, LG, c.FILL["n_fill"]) * LG
    h = A.h(T, w)
    Tc = A.wetbulb(T, w) + 8.0
    for _ in range(60):
        new, r, Lb = m.poppe_cold_for_hot(A, Tc + Rg, c.M_SEC, G, Ntu, h, w, c.CW_SEC, Lef=Lef, steps=steps)
        if abs(new - Tc) < 1e-7:
            break
        Tc = new
    return {"Tc": new, "Th": new + Rg, "E": c.M_SEC - Lb, "Lb": Lb, "T_out": r["T_air_out"], "w_in": w,
            "w_out": r["w_out"], "h_out": r["h_out"], "rh_out": A.rh_from_w(r["T_air_out"], r["w_out"]),
            "Q_water": (c.M_SEC * (new + Rg) - Lb * new) * c.CW_SEC, "Q_air": G * (r["h_out"] - h), "G": G}


@c.memo
def base(save=False):
    """The ten-megawatt run of the design day: every water number of the chapter comes from here."""
    res = run_duty(c.TDB, design_air()[0], steps=200)
    if save:
        r = Report()
        r.line("Chapter 49: the ten-megawatt run (range held), marching model, design day")
        for k, v in res.items():
            r.kv(k, v, ".6g")
        r.kv("net heat, make-up at cold-water temperature", (res["Q_water"] - res["E"] * c.CW_SEC * res["Tc"]) / 1e6, ".4f", "MW")
        r.save(out("l_d_base"))
    return res


# [start: cost]
@c.memo
def cost(save=False):
    """What the two Merkel assumptions cost: marching model against Merkel, same fill."""
    w, h_in = design_air()
    Th, cw = c.T_HOT_WATER, c.CW_SEC
    G = c.M_SEC / 1.0
    Ntu = m.merkel_demand(Th, c.T_SEC_IN, h_in, 1.0, cw, A.h_sat, n=200) * 1.0      # KaV/L * (L/G)
    mer = m.poppe_cold_for_hot(A, Th, c.M_SEC, G, Ntu, h_in, w, cw, merkel=True)
    rows = []
    res = {"Ntu": Ntu, "merkel_Tc": mer[0]}
    for lef in (c.FILL["Le_f_low"], 1.0, c.FILL["Le_f_high"]):
        Tcw, r, Lb = m.poppe_cold_for_hot(A, Th, c.M_SEC, G, Ntu, h_in, w, cw, Lef=lef)
        E = c.M_SEC - Lb
        rows.append([lef, Tcw, Tcw - mer[0], E, r["T_air_out"], r["w_out"]])
        res[f"Le_{lef:.2f}"] = {"Tc": Tcw, "E": E, "T_air_out": r["T_air_out"], "w_out": r["w_out"]}
    # march-resolution check on the base case: three resolutions, so a convergence ESTIMATE
    conv = []
    for st in (20, 50, 200):
        Tcx, rx, Lbx = m.poppe_cold_for_hot(A, Th, c.M_SEC, G, Ntu, h_in, w, cw, Lef=1.0, steps=st)
        conv.append((st, Tcx))
    res["conv"] = conv
    Tc1, r1, Lb1 = m.poppe_cold_for_hot(A, Th, c.M_SEC, G, Ntu, h_in, w, cw, Lef=1.0, steps=200)
    # energy audit of the marching model: heat given up by the water against heat gained by the air
    Q_air = G * (r1["h_out"] - h_in)
    Q_water = c.M_SEC * cw * Th - Lb1 * cw * Tc1
    # basis of the all-latent estimate: h_fg at the MEAN secondary water temperature, the same
    # basis lesson c uses, so the two printed E values are one number
    T_mean = c.T_SEC_IN + c.RANGE / 2
    res.update(Q_air=Q_air, Q_water=Q_water, E_latent=c.Q_DUTY / A.latent(T_mean), Lb=Lb1, T_mean=T_mean)
    # the same tower with the RANGE held at duty/(m cw) instead of the hot water: fixed point
    Tc_r = Tc1
    for _ in range(30):
        Tc_new = m.poppe_cold_for_hot(A, Tc_r + c.RANGE, c.M_SEC, G, Ntu, h_in, w, cw, Lef=1.0, steps=50)[0]
        if abs(Tc_new - Tc_r) < 1e-9:
            break
        Tc_r = Tc_new
    res["Tc_range_held"] = Tc_r
    # Merkel's own air-exit humidity: all the heat is latent+sensible by the enthalpy line
    mer_r = m.poppe(A, mer[0], c.M_SEC, G, Ntu, h_in, w, cw, 1.0, True, steps=200)
    res["merkel_w_out"], res["merkel_E_from_w"] = mer_r["w_out"], G * (mer_r["w_out"] - w)
    if save:
        r = Report()
        r.line("Chapter 49, lesson d4: the price of the two Merkel assumptions")
        r.kv("fill, Ntu = hD a V / G", Ntu, ".6f", "")
        r.kv("hot water given", Th, ".4f", "degC")
        r.line()
        r.kv("Merkel (marched) cold water", mer[0], ".4f", "degC")
        r.line()
        r.table(["Le_f", "cold C", "minus Merkel", "E kg/s", "T air out", "w out"],
                rows, [".2f", ".4f", ".4f", ".4f", ".3f", ".5f"])
        r.line()
        for st, Tcx in conv:
            r.kv(f"marching, {st} steps: cold water", Tcx, ".5f", "degC")
        r.kv("cold water, range held at R (hot follows)", Tc_r, ".4f", "degC")
        r.kv("  minus the hot-water-held answer", Tc_r - Tc1, ".4f", "K")
        r.kv("difference 50 - 20 steps", conv[1][1] - conv[0][1], ".2e", "K")
        r.kv("difference 200 - 50 steps", conv[2][1] - conv[1][1], ".2e", "K")
        r.kv("heat gained by air (base)", Q_air / 1e6, ".4f", "MW")
        r.kv("heat lost by water (base)", Q_water / 1e6, ".4f", "MW")
        r.kv("water minus air, relative", (Q_water - Q_air) / Q_air, ".2e", "")
        r.kv("h_fg basis: mean secondary water", res["T_mean"], ".4f", "degC")
        r.kv("E if all heat were latent", res["E_latent"], ".4f", "kg/s")
        r.kv("E from marched humidity (base)", c.M_SEC - Lb1, ".4f", "kg/s")
        r.kv("Merkel: E from its own w_out", res["merkel_E_from_w"], ".4f", "kg/s")
        r.save(out("l_d_cost"))
    return res
# [end: cost]


if __name__ == "__main__":
    merkel(True)
    sizing(True)
    base(True)
    cost(True)
    print("l_d: ok")
