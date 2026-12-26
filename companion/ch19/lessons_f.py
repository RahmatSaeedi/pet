"""Chapter 19, group f: the chopped-cosine axial shape, the coolant temperature
along the channel, the wall and meat-centre temperatures along the plate and
the position of their maxima, and the hot plate with the benchmark peaking and
Chapter 15's rods-in shapes.

Outputs: expected/l_cosine.txt, l_coolant.txt, l_wall.txt, l_hot.txt; plot
data diagrams/data/ch19-axial.csv, ch19-rods.csv.
"""
from __future__ import annotations

import math

import numpy as np

from c19 import R, Report, write_csv, model, plate, ch13, ch15, ch15_axial, delta_axial
from c19 import flow_bases, water_props


def common():
    p = plate()
    c13 = ch13()
    Ht = p.H + 2 * delta_axial()
    qmean = (1 - p.fd) * p.P / p.area          # plate surface flux, W/m2
    Rtot = 1 / c13["h"] + p.c / p.kc + p.a / (2 * p.km)
    return p, c13, Ht, qmean, Rtot


def cosine():
    p, c13, Ht, qmean, Rtot = common()
    r = Report()
    r.kv("active height H", p.H * 100, ".1f", "cm")
    r.kv("axial savings delta (Ch 10)", delta_axial() * 100, ".1f", "cm")
    r.kv("extrapolated height H_e = H + 2 delta", Ht * 100, ".1f", "cm")
    fz = model.chopped_cosine_fz(p.H, Ht)
    r.kv("peak / mean, chopped cosine", fz, ".4f")
    r.kv("edge / peak, cos(pi H / 2H_e)", math.cos(math.pi * p.H / (2 * Ht)), ".4f")
    d15 = R("plate19.jaeri_axial_extrapolation_mm") * 1e-3
    r.kv("JAERI delta 15 mm: peak / mean", model.chopped_cosine_fz(p.H, p.H + 2 * d15), ".4f")
    r.kv("delta that gives 1.5 exactly", model.delta_for_fz(p.H, 1.5) * 1e3, ".2f", "mm")
    rows = []
    for d_cm in (0.0, 1.5, 4.0, 8.0, 15.0, 30.0, 1e6):
        Hx = p.H + 2 * d_cm * 1e-2
        rows.append(["inf" if d_cm > 1e5 else f"{d_cm:.1f}", model.chopped_cosine_fz(p.H, Hx),
                     math.cos(math.pi * p.H / (2 * Hx))])
    r.table(["delta cm", "peak/mean", "edge/peak"], rows, ["", ".4f", ".4f"])
    r.kv("limit delta = 0: pi/2", math.pi / 2, ".4f")
    r.save("companion/ch19/expected/l_cosine.txt")


def coolant():
    p, c13, Ht, qmean, Rtot = common()
    r = Report()
    Wp = c13["W"] / p.n_plates
    cp = c13["Wcp"] / c13["W"]
    dT = p.P / p.n_plates / (Wp * cp)
    r.kv("Ch 20 mean channel velocity", c13["v"], ".3f", "m/s")
    r.kv("551 inner channels x inner flow", c13["W"], ".2f", "kg/s")
    r.kv("flow per channel (inner channel)", Wp, ".4f", "kg/s")
    r.kv("cp of the water (Ch 13)", cp, ".1f", "J/(kg K)")
    r.kv("plate power (all power)", p.P / p.n_plates, ".0f", "W")
    r.kv("rise in the mean channel", dT, ".3f", "K")
    fb = flow_bases()
    c38 = water_props(R("hrr.inlet_temperature"))["cp"] * 1e3
    r.line("three bases for 'the mean rise' (10 MW, cp of water at 38 C; U-902)")
    r.kv("cp at 38 C (NIST isobar, Ch 13 register)", c38, ".1f", "J/(kg K)")
    rows = [["551 inner channels (this chapter)", c13["W"], p.P / (c13["W"] * c38)],
            ["flow through the elements (Ch 20)", fb["W_el"], p.P / (fb["W_el"] * c38)],
            ["loop flow (Ch 13 = Ch 22 nominal)", fb["W_loop"], p.P / (fb["W_loop"] * c38)]]
    r.table(["basis", "flow kg/s", "rise K"], rows, ["", ".2f", ".3f"])
    r.kv("inner flow vs element flow, base elements",
         100 * (c13["W"] / fb["W_el"] - 1), "+.2f", "%")
    r.kv("this rise vs element rise, base element rise",
         100 * (fb["W_el"] / c13["W"] - 1), "+.2f", "%")
    r.kv("Ch 20 coolant-rise factor of its hot channel", fb["rise_factor_hot"], ".4f")
    r.kv("element rise x that factor", p.P / (fb["W_el"] * c38) * fb["rise_factor_hot"], ".3f", "K")
    Tin = R("hrr.inlet_temperature")
    s = np.array([-0.30, -0.15, 0.0, 0.15, 0.30])
    Tb = model.coolant_T(s, Tin, dT, p.H, Ht)
    r.line("mean channel, s from the midplane along the flow (inlet at -30)")
    r.table(["s cm", "T_b C", "share of rise"], [[si * 100, ti, (ti - Tin) / dT]
                                                 for si, ti in zip(s, Tb)], [".0f", ".3f", ".4f"])
    r.kv("half of the rise at the midplane", (model.coolant_T(0.0, Tin, dT, p.H, Ht) - Tin) / dT,
         ".4f")
    r.save("companion/ch19/expected/l_coolant.txt")
    return dT


def wall():
    p, c13, Ht, qmean, Rtot = common()
    dT = coolant()
    Tin = R("hrr.inlet_temperature")
    h = c13["h"]
    fz = model.chopped_cosine_fz(p.H, Ht)
    q0 = qmean * fz
    r = Report()
    r.kv("mean plate flux (plate share)", qmean * 1e-4, ".3f", "W/cm2")
    r.kv("its midplane peak q0 = F_z x mean", q0 * 1e-4, ".3f", "W/cm2")
    r.kv("R_tot = 1/h + c/k_c + a/(2k_m)", Rtot * 1e6, ".3f", "1e-6 m2K/W")
    sw = model.s_max(dT, q0, 1 / h, p.H, Ht)
    sm = model.s_max(dT, q0, Rtot, p.H, Ht)
    for name, ss, RR in (("wall", sw, 1 / h), ("meat centre", sm, Rtot)):
        T = model.axial_profile(ss, Tin, dT, q0, RR, p.H, Ht)
        r.kv(f"{name}: s of the maximum", ss * 100, "+.2f", "cm")
        r.kv(f"{name}: maximum", float(T), ".3f", "C")
        r.kv(f"{name}: at the midplane", float(model.axial_profile(0.0, Tin, dT, q0, RR, p.H, Ht)),
             ".3f", "C")
    r.kv("outlet water", Tin + dT, ".3f", "C")
    r.kv("tan argument dT h /(2 q0 sin)", dT * h / (2 * q0 * math.sin(math.pi * p.H / (2 * Ht))),
         ".4f")
    r.save("companion/ch19/expected/l_wall.txt")
    s = np.linspace(-p.H / 2, p.H / 2, R("ch19.axial_mesh"))
    write_csv("diagrams/data/ch19-axial.csv", ["s_cm", "Tb", "Tw", "Tm", "q_rel"],
              [[si * 100, tb, tw, tm, math.cos(math.pi * si / Ht) * fz] for si, tb, tw, tm in zip(
                  s, model.coolant_T(s, Tin, dT, p.H, Ht),
                  model.axial_profile(s, Tin, dT, q0, 1 / h, p.H, Ht),
                  model.axial_profile(s, Tin, dT, q0, Rtot, p.H, Ht))])


def hot_cases():
    """The plates of the chapter: mean, specification hot plate (F_RL 1.4,
    chopped cosine with F_z 1.5 by the JAERI 15 mm length, no engineering
    factor), ANL-limiting plate (F_RL 1.581, the core with an ALUMINIUM block
    in the trap, chopped cosine 1.311). The hottest plate of our core (trap
    full of water, Ch 15's model) is added by hot() only."""
    p, c13, Ht, qmean, Rtot = common()
    d15 = R("plate19.jaeri_axial_extrapolation_mm") * 1e-3
    return [("mean plate", 1.0, Ht), ("spec hot plate", R("hrr.hcf_radial_local"), p.H + 2 * d15),
            ("ANL limiting plate", ch15()["RL_anl"], Ht)]


def hot():
    p, c13, Ht, qmean, Rtot = common()
    dT = p.P / p.n_plates / (c13["Wcp"] / p.n_plates)
    Tin = R("hrr.inlet_temperature")
    h = c13["h"]
    r = Report()
    r.line("cosine plates (rise in the channel x F_RL; flow of the mean channel)")
    rows = []
    for name, frl, Hx in hot_cases() + [("trap, 12 cells", ch15()["RL_model"], Ht),
                                        ("trap, converged", ch15()["RL_lim"], Ht)]:
        fz = model.chopped_cosine_fz(p.H, Hx)
        q0 = qmean * frl * fz
        dTx = dT * frl
        sw = model.s_max(dTx, q0, 1 / h, p.H, Hx)
        sm = model.s_max(dTx, q0, Rtot, p.H, Hx)
        Tw = float(model.axial_profile(sw, Tin, dTx, q0, 1 / h, p.H, Hx))
        Tm = float(model.axial_profile(sm, Tin, dTx, q0, Rtot, p.H, Hx))
        rows.append([name, frl, fz, q0 * 1e-4, Tin + dTx, sw * 100, Tw, sm * 100, Tm])
    r.table(["plate", "F_RL", "F_z", "q0", "T_out", "s_w", "T_w max", "s_m", "T_m max"],
            rows, ["", ".3f", ".3f", ".2f", ".2f", "+.1f", ".2f", "+.1f", ".2f"])
    r.line("units: q0 W/cm2; s cm from the midplane along the flow; T C")
    # the hottest wall of this core: converged factor, and what moves it
    est = R("ch19.core_estimates")
    fz = model.chopped_cosine_fz(p.H, Ht)
    q0 = qmean * fz
    s1 = model.s_max(dT, q0, 1 / h, p.H, Ht)
    water = float(model.coolant_T(s1, 0.0, dT, p.H, Ht))
    film = q0 / h * math.cos(math.pi * s1 / Ht)
    F = ch15()["RL_lim"]
    r.kv("converged factor F_RL (Ch 15)", F, ".2f")
    r.kv("wall with it: 38 + F (water + film)", Tin + F * (water + film), ".2f", "C")
    r.kv("  water part, film part", f"{F * water:.2f}, {F * film:.2f}", "", "K")
    r.kv("  h 20 % larger", F * film * (1 / 1.2 - 1), "+.1f", "K")
    r.kv("  h 20 % smaller", F * film * (1 / 0.8 - 1), "+.1f", "K")
    fw = est["water_rise_factor"]
    for ff in (F, est["film_factor_local_high"]):
        r.kv(f"  water factor {fw}, film factor {ff:.2f}", Tin + fw * water + ff * film, ".1f", "C")
    f3 = R("hrr_control15.axial_peak_rods50_factor")
    r.kv("rods half in, best value: 38 + rise x 1.15", Tin + F * (water + film) * f3, ".1f", "C")
    r.kv("  1.876 x (water + film) x 0.15", ch15()["RL_model"] * (water + film) * (f3 - 1), ".1f", "K")
    # rods-in shapes of Chapter 15 (heights above the bottom; flow downward)
    z, cols = ch15_axial()
    zz = np.array(z) * 1e-2
    frl = ch15()["RL_model"]          # same core as the axial shapes (Ch 15)
    r.line("hottest plate of the water-trap core with Ch 15's axial shapes (rods % out)")
    rows, ups = [], []
    store = {}
    for key in ("p100", "p50"):
        f = np.array(cols[key])
        Tb, Tw = model.axial_numeric(zz, f, Tin, dT * frl, qmean * frl, 1 / h, p.H)
        _, Tm = model.axial_numeric(zz, f, Tin, dT * frl, qmean * frl, Rtot, p.H)
        iw, im = int(np.argmax(Tw)), int(np.argmax(Tm))
        rows.append([key[1:], f.max(), z[int(np.argmax(f))], z[iw], Tw[iw], z[im], Tm[im]])
        ups.append([key[1:], z[iw], (Tb[iw] - Tin) / (dT * frl), Tb[iw], f[iw]])
        store[key] = (Tb, Tw, Tm)
    r.table(["rods", "peak/mean", "z peak", "z_w", "T_w max", "z_m", "T_m max"], rows,
            ["", ".3f", ".1f", ".1f", ".2f", ".1f", ".2f"])
    r.table(["rods", "z_w", "upstream", "T_b at z_w", "f at z_w"], ups,
            ["", ".1f", ".4f", ".2f", ".3f"])
    r.line("z cm above the bottom of the fuel; the water enters at z = 60; s = 30 - z")
    r.line("upstream = share of the plate power made above z_w, on the way of the water")
    r.save("companion/ch19/expected/l_hot.txt")
    # pencil case: two halves, 65 and 35 per cent of the power, each uniform
    qh = 2 * 0.65 * qmean * frl
    dh = dT * frl
    r = Report()
    r.kv("channel rise x 1.876", dh, ".2f", "K")
    r.kv("flux of the 65 % half", qh * 1e-4, ".1f", "W/cm2")
    r.kv("its film drop", qh / h, ".1f", "K")
    r.kv("lower half 65 %: wall at the outlet", Tin + dh + qh / h, ".1f", "C")
    r.kv("upper half 65 %: water at the middle", Tin + 0.65 * dh, ".1f", "C")
    r.kv("upper half 65 %: wall at the middle", Tin + 0.65 * dh + qh / h, ".1f", "C")
    zlow = zz <= 0.30
    f50 = np.array(cols["p50"])
    r.kv("Ch 15's curve: share of the lower half", float(np.trapezoid(f50[zlow], zz[zlow]) /
                                                        np.trapezoid(f50, zz)), ".2f")
    r.save("companion/ch19/expected/l_halves.txt")
    write_csv("diagrams/data/ch19-rods.csv", ["z_cm", "q100", "q50", "Tw100", "Tw50", "Tb100",
                                               "Tb50", "s_cm"],
              [[zi, a, b, c, d, e, f, 30 - zi] for zi, a, b, c, d, e, f in zip(
                  z, cols["p100"], cols["p50"], store["p100"][1], store["p50"][1],
                  store["p100"][0], store["p50"][0])])


def scaling():
    """Mean-plate maxima vs power (flow fixed) and vs flow (power fixed), with
    h proportional to flow^0.8 (Chapter 13's teaching assumption)."""
    p, c13, Ht, qmean, Rtot = common()
    n = R("ch13.heat_transfer")["flow_exponent"]
    Tin = R("hrr.inlet_temperature")
    dT0 = p.P / c13["Wcp"]
    fz = model.chopped_cosine_fz(p.H, Ht)
    r = Report()
    r.kv("flow exponent of h (Ch 13)", n, ".1f")

    def maxima(pw, fl):
        h = c13["h"] * fl ** n
        dT = dT0 * pw / fl
        q0 = qmean * fz * pw
        Rm = 1 / h + p.c / p.kc + p.a / (2 * p.km)
        sw = model.s_max(dT, q0, 1 / h, p.H, Ht)
        sm = model.s_max(dT, q0, Rm, p.H, Ht)
        return (dT, sw, float(model.axial_profile(sw, Tin, dT, q0, 1 / h, p.H, Ht)),
                float(model.axial_profile(sm, Tin, dT, q0, Rm, p.H, Ht)))

    r.line("mean plate, power changed at nominal flow")
    rows = []
    for pw in (0.25, 0.5, 0.75, 1.0, 1.1, 1.2):
        dT, sw, Tw, Tm = maxima(pw, 1.0)
        rows.append([pw * 10, dT, sw * 100, Tw, Tw - Tin, Tm])
    r.table(["P MW", "dT_ch K", "s_w cm", "T_w max", "T_w - T_in", "T_0 max"], rows,
            [".1f", ".3f", "+.2f", ".2f", ".2f", ".2f"])
    r.line("mean plate, flow changed at 10 MW")
    rows = []
    for fl in (2.0, 1.0, 0.9, 0.8, 0.7, 0.6, 0.5):
        dT, sw, Tw, Tm = maxima(1.0, fl)
        rows.append([fl, c13["h"] * fl ** n, dT, sw * 100, Tw, Tm])
    r.table(["flow", "h W/m2K", "dT_ch K", "s_w cm", "T_w max", "T_0 max"], rows,
            [".2f", ".0f", ".3f", "+.2f", ".2f", ".2f"])
    r.kv("film drop share at half flow, midplane", (1 / (c13["h"] * 0.5 ** n)) /
         (1 / (c13["h"] * 0.5 ** n) + p.c / p.kc + p.a / (2 * p.km)), ".4f")
    r.save("companion/ch19/expected/l_scaling.txt")


def measure():
    """Inverse use of the chapter's relations: channel power from a measured
    outlet rise, and h from a wall-minus-water reading; first-order
    uncertainties for teaching reading errors (A-376)."""
    p, c13, Ht, qmean, Rtot = common()
    m = R("ch19.measurement_case")
    r = Report()
    Wp = c13["W"] / p.n_plates
    cp = c13["Wcp"] / c13["W"]
    for name, dT in (("mean channel", p.P / c13["Wcp"]),
                     ("ANL limiting channel", p.P / c13["Wcp"] * ch15()["RL_anl"])):
        P = Wp * cp * dT
        u = math.sqrt((m["u_dT_K"] / dT) ** 2 + m["u_flow_rel"] ** 2)
        r.line(f"{name}: rise {dT:.3f} K, power {P:.0f} W, rel. u {u:.4f}")
    r.kv("ratio of the two rises = F_RL", ch15()["RL_anl"], ".3f")
    u_ratio = math.sqrt(2) * m["u_dT_K"] / (p.P / c13["Wcp"])
    r.kv("rel. u of a ratio (same flow)", u_ratio, ".4f")
    # h from (T_w - T_b) at the midplane of the mean plate
    fz = model.chopped_cosine_fz(p.H, Ht)
    q0 = qmean * fz
    d = q0 / c13["h"]
    r.kv("midplane q'' of the mean plate", q0 * 1e-4, ".2f", "W/cm2")
    r.kv("film drop q''/h", d, ".3f", "K")
    u_h = math.sqrt((m["u_Tdiff_K"] / d) ** 2 + m["u_qpp_rel"] ** 2)
    r.kv("rel. u of h from one reading", u_h, ".4f")
    # a thermocouple 0.3 mm under the clad surface reads the clad, not the wall
    r.kv("clad drop over the tip depth", q0 * m["tip_depth_mm"] * 1e-3 / p.kc, ".3f", "K")
    r.kv("rel. error of h from it, h d / k_c", c13["h"] * m["tip_depth_mm"] * 1e-3 / p.kc, ".4f")
    qh = qmean * ch15()["product"]
    r.kv("same tip offset at the spec hot spot", qh * m["tip_depth_mm"] * 1e-3 / p.kc, ".3f", "K")
    r.save("companion/ch19/expected/l_measure.txt")


def axcond():
    """Net axial conduction per metre of plate at the midplane of the mean
    plate (curvature of the wall temperature) against the linear power."""
    p, c13, Ht, qmean, Rtot = common()
    q0 = qmean * model.chopped_cosine_fz(p.H, Ht)
    curv = q0 / c13["h"] * (math.pi / Ht) ** 2          # |d2T_w/ds2| at s = 0
    A = 2 * (p.a + p.c) * p.w                            # plate cross-section, m2
    r = Report()
    r.kv("|d2T_w/ds2| at the midplane", curv, ".1f", "K/m2")
    r.kv("plate cross-section (whole width)", A * 1e6, ".1f", "mm2")
    r.kv("net axial conduction per metre", p.kc * A * curv, ".2f", "W/m")
    lin = qmean * 2 * p.w * model.chopped_cosine_fz(p.H, Ht)
    r.kv("linear power at the midplane", lin, ".0f", "W/m")
    r.kv("ratio", p.kc * A * curv / lin, ".2e")
    r.save("companion/ch19/expected/l_axcond.txt")


if __name__ == "__main__":
    axcond()
    measure()
    cosine()
    wall()
    hot()
    scaling()
