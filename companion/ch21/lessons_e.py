"""Lessons 21-e: boiling. Superheat of a vapour nucleus (l_nucleus.txt),
ONB by tangency (Davis-Anderson) and Bergles-Rohsenow (l_onb.txt), ONB in
the HRR hot channel and the reconciliation with Chapters 15 and 17
(l_onbhrr.txt). Plot data diagrams/data/ch21-onb.csv.
Teaching results - not design values."""
from __future__ import annotations

import math

import common as c
import model
from common import Report, R, write_csv


def nucleus():
    sat = c.sat()
    Tk = sat["T"] + 273.15
    rep = Report()
    rep.line("Superheat a vapour nucleus needs at 1.7 bar (Young-Laplace +")
    rep.line("Clausius-Clapeyron, dT = 2 sigma T_sat / (r rho_v h_fg))")
    rep.kv("T_sat", sat["T"], ".2f", "C")
    rep.kv("surface tension sigma", sat["sigma"], ".6f", "N/m")
    rep.kv("vapour density rho_v", sat["rho_v"], ".5f", "kg/m3")
    rep.kv("latent heat h_fg", sat["h_fg"] / 1e3, ".2f", "kJ/kg")
    rows = []
    nif = R("ch21_water.if97_region4_n")
    for r_um in (0.5, 1.0, 2.0, 4.88, 7.0, 10.0, 50.0):
        r = r_um * 1e-6
        dp = 2 * sat["sigma"] / r
        lin = model.nucleus_superheat(r, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
        ex = model.nucleus_superheat_exact(r, sat["sigma"], 1.7, nif)
        rows.append([r_um, dp / 1e5, dp / 1.7e5, lin, ex, lin / ex - 1])
    rep.table(["r um", "dp bar", "dp/p", "linear K", "exact K", "lin/ex-1"], rows,
              [".2f", ".4f", ".3f", ".2f", ".2f", "+.3f"])
    rep.line("exact = T_sat(p + 2 sigma/r) - T_sat(p), IAPWS-IF97 Region 4")
    rep.kv("IF97 T_sat at 1.5 / 1.7 / 2.0 bar",
           f"{model.t_sat_if97(1.5, nif):.2f} / {model.t_sat_if97(1.7, nif):.2f} / "
           f"{model.t_sat_if97(2.0, nif):.2f}", unit="C")
    # slope of the saturation curve: Clausius-Clapeyron vs NIST points
    t = R("ch21_water.sat_curve")
    slope_nist = (t["T_C"][3] - t["T_C"][1]) / (t["p_bar"][3] - t["p_bar"][1])
    v_fg = 1 / sat["rho_v"] - 1 / sat["rho_l"]
    slope_cc = Tk * v_fg / sat["h_fg"] * 1e5          # K per bar
    rep.kv("dT_sat/dp, Clausius-Clapeyron", slope_cc, ".2f", "K/bar")
    rep.kv("dT_sat/dp, NIST 1.6 -> 1.8 bar", slope_nist, ".2f", "K/bar")
    rep.save("companion/ch21/expected/l_nucleus.txt")


def onb():
    sat = c.sat()
    Tk = sat["T"] + 273.15
    k_l = sat["k_l"]
    rep = Report()
    rep.line("Onset of nucleate boiling at 1.7 bar: tangency vs Bergles-Rohsenow")
    rows = []
    out = []
    for q_kW in (100, 200, 300, 400, 577.8, 800, 1000, 1500):
        q = q_kW * 1e3
        da = model.davis_anderson_dT(q, k_l, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
        br = model.bergles_rohsenow_dT(q, 1.7)
        r_star = model.tangency_radius(q, k_l, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
        rows.append([q_kW, da, br, br / da, r_star * 1e6])
    rep.table(["q kW/m2", "dT DA K", "dT BR K", "BR/DA", "r* um"], rows,
              [".1f", ".2f", ".2f", ".3f", ".2f"])
    n = 2.16 / 1.7 ** 0.0234
    rep.kv("BR exponent 2.16/p^0.0234 at 1.7 bar", n, ".4f")
    rep.kv("BR constant 1082.9 p^1.156", 1082.9 * 1.7 ** 1.156, ".1f")
    q = 577.8e3
    rep.kv("hot spot: (q / 1999.8)^(1/n) / 1.8", (q / (1082.9 * 1.7 ** 1.156)) ** (1 / n) / 1.8, ".3f", "K")
    nif = R("ch21_water.if97_region4_n")
    rep.line("tangency at the hot-spot flux, three versions:")
    lin = model.davis_anderson_dT(q, k_l, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
    ex1 = model.tangency_exact(q, k_l, sat["sigma"], 1.7, nif)
    ex16 = model.tangency_exact(q, k_l, sat["sigma"], 1.7, nif, c_tip=1.6)
    rep.kv("  linear superheat, tip at r", lin, ".2f", "K")
    rep.kv("  exact superheat, tip at r", ex1["dT_w"], ".2f", "K")
    rep.kv("    r* exact", ex1["r_star"] * 1e6, ".2f", "um")
    rep.kv("  exact superheat, tip at 1.6 r", ex16["dT_w"], ".2f", "K")
    rep.kv("  Bergles-Rohsenow", model.bergles_rohsenow_dT(q, 1.7), ".2f", "K")
    rep.kv("  linear/exact - 1, exact/BR - 1",
           f"{lin / ex1['dT_w'] - 1:+.3f}  {ex1['dT_w'] / model.bergles_rohsenow_dT(q, 1.7) - 1:+.3f}")
    rep.kv("  B = 2 sigma T_sat / (rho_v h_fg) at 1.7 bar",
           2 * sat["sigma"] * Tk / (sat["rho_v"] * sat["h_fg"]), ".4e", "K m")
    # household kettle: the same tangency law near 1 bar, at a kettle-bottom flux
    s1 = c.sat_1bar()
    T1 = s1["T"] + 273.15
    B1 = 2 * s1["sigma"] * T1 / (s1["rho_v"] * s1["h_fg"])
    rep.line(f"household kettle, NIST saturation row at {s1['p_bar']:.4f} bar ({s1['T']:.2f} C):")
    rep.kv("  B = 2 sigma T_sat / (rho_v h_fg)", B1, ".4e", "K m")
    for qk in (50.0, 100.0, 200.0):
        dT1 = model.davis_anderson_dT(qk * 1e3, s1["k_l"], s1["sigma"], T1, s1["rho_v"], s1["h_fg"])
        rep.kv(f"  tangency superheat 2 sqrt(B q/k) at {qk:.0f} kW/m2", dT1, ".2f", "K")
    for i in range(41):
        qq = 10 ** (4.5 + i * 2.0 / 40)
        out.append([qq / 1e3, model.davis_anderson_dT(qq, k_l, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"]),
                    model.bergles_rohsenow_dT(qq, 1.7)])
    write_csv("diagrams/data/ch21-onb.csv", ["q_kWm2", "dT_DA", "dT_BR"], out)
    # tangency picture at the hot-spot flux: liquid superheat T(y) - T_sat for the
    # wall at tangency, and the superheat a nucleus of radius y needs
    q = 577.8e3
    dTw = model.davis_anderson_dT(q, k_l, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
    rows = []
    for i in range(1, 121):
        y = i * 0.15e-6
        rows.append([y * 1e6, dTw - q * y / k_l,
                     model.nucleus_superheat(y, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])])
    write_csv("diagrams/data/ch21-nucleus.csv", ["y_um", "liquid", "needed"], rows)
    rep.save("companion/ch21/expected/l_onb.txt")


def onbhrr():
    s = c.reference()
    rep = Report()
    rep.line("ONB in the HRR hot channel (benchmark factors; teaching model)")
    p = c.hot_channel(s)
    rep.kv("smallest T_ONB - T_w at 10 MW", c.onb_margin_K(p), ".2f", "K")
    r = c.onb_power_ratio(s)
    rep.kv("ONB power ratio r (flow fixed)", r, ".3f")
    rep.kv("  power at first ONB", r * s["P"] / 1e6, ".2f", "MW")
    pr = c.hot_channel(s, r=r)
    j = min(range(len(pr["z"])), key=lambda k: pr["TONB"][k] - pr["Tw"][k])
    rep.kv("  where (z from inlet)", pr["z"][j] * 100, ".2f", "cm")
    rep.kv("  wall temperature there", pr["Tw"][j], ".2f", "C")
    rep.kv("  bulk there", pr["Tb"][j], ".2f", "C")
    rep.kv("  heat flux there", pr["q"][j] / 1e3, ".1f", "kW/m2")
    rep.kv("  outlet at that power", pr["T_out"], ".2f", "C")
    mid = len(p["z"]) // 2
    rep.line()
    rep.line("ladder: from the Ch 17 point model to this chapter's channel")
    rows = [["Ch 17 WE 17-4 printed", "3.400", "1.7", "mid", 47.272]]
    s1 = dict(s, v_nom=c.v551(), p_profile=None)
    s2 = dict(s, p_profile=None)
    for name, ss, vv, pp in (("this model, Ch 17 inputs", s1, "3.400", "1.7"),
                             ("+ Ch 20 velocity", s2, f"{s['v_nom']:.3f}", "1.7"),
                             ("+ Ch 20 pressure (base)", s, f"{s['v_nom']:.3f}", "p(z)")):
        pr = c.hot_channel(ss)
        rows.append([name, vv, pp, "mid", pr["TONB"][mid] - pr["Tw"][mid]])
    rows.append(["base, whole channel", f"{s['v_nom']:.3f}", "p(z)", "min", c.onb_margin_K(p)])
    rep.table(["model", "v m/s", "p bar", "where", "gap K"], rows, ["", "", "", "", ".3f"])
    pr1 = c.hot_channel(s1)
    rep.kv("Ch 17 inputs: h at midplane", pr1["h"][mid], ".0f", "W/(m2 K)")
    rep.kv("Ch 17 inputs: wall at midplane", pr1["Tw"][mid], ".3f", "C")
    rep.kv("Ch 15 teaching wall (all power, mean h)", 78.0, ".1f", "C")
    rep.kv("base: wall at midplane", p["Tw"][mid], ".2f", "C")
    rep.kv("  h at the midplane", p["h"][mid], ".0f", "W/(m2 K)")
    rep.save("companion/ch21/expected/l_onbhrr.txt")


if __name__ == "__main__":
    nucleus()
    onb()
    onbhrr()
