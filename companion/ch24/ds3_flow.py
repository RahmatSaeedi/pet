"""DS-III tasks 1-3: heat source, flow basis, plate temperatures, margins.

Owner chapters (read by name):
  Ch 19 hand-over (heat source, plate temperatures, mean-channel flow);
  Ch 20 hand-over (velocities, element flows, bypass) and its `common`
        (water properties, nominal flow);
  Ch 21 hand-over and printed margins (hot channel, ratios);
  Ch 22 printed bundle velocity.
New arithmetic (the synthesis of these tasks): the energy balance of the
core through three flow bases, and the velocity read through the three
bases the chapters used. Margins stay ratios; no limit appears here.

Writes expected/ds3_flow.txt.
"""
from __future__ import annotations

import math

from ds3_lib import (R, Report, handover, load, pct_of, read_cols,
                     read_kv)

N_PLATE_CH = int(R("hyd20.flow_channels_per_plate"))   # 551 (Ch 19, 20, 22)
SK_LOW = 0.67          # lower edge of the Sudo-Kaminaga data (Ch 21, -33 %)
N_STD, N_CTL = int(R("hrr.n_standard")), int(R("hrr.n_control"))


def two_channels() -> dict:
    """The two hot channels of Chapter 21 at their hottest wall point, by
    name: `bench` with the benchmark factors (1.4 x 1.5 x 1.2) and `ours`,
    the core of the reference state, with the water-filled trap. Local flux,
    bulk, film drop and h come from Chapter 21's own functions; the two power
    ratios to onset are also counted by hand here:
      OFI = R (T_sat,out - T_in) / rise   (Whittle-Forgan, exact);
      ONB ~ 1 + gap / (T_w - T_in)        (T_ONB and h held fixed: low)."""
    c21, d21 = load(21, "common"), load(21, "lessons_d")
    s_wt, f = d21.water_trap_state()
    spec = c21.reference()
    one = spec["F_RL"] * spec["F_E"]
    out = {}
    for name, base, fac in (
            ("bench", dict(spec, F_RL=1.0), (one, one, one)),
            ("ours", s_wt, (f["Fq"], f["Fbulk"], f["Ffilm"]))):
        p = c21.factored(base, *fac)
        k = c21.ratios(base, *fac)
        j = max(range(len(p["z"])), key=lambda i: p["Tw"][i])
        film = p["Tw"][j] - p["Tb"][j]
        t_in = base["T_in"]
        out[name] = dict(
            z=100 * p["z"][j], q=p["q"][j], qmax=max(p["q"]), Tb=p["Tb"][j],
            film=film, h=p["q"][j] / film, Tw=p["Tw"][j], T_out=p["T_out"],
            rise=p["dT_rise"], Tsat_out=p["Tsat"][-1], R=k["R_wf"],
            gap=k["gap"], onb=k["onb"], ofi=k["ofi"], mirshak=k["chfr_m"],
            sk=k["chfr_sk"], t_in=t_in,
            ofi_hand=k["R_wf"] * (p["Tsat"][-1] - t_in) / p["dT_rise"],
            onb_hand=1 + k["gap"] / (p["Tw"][j] - t_in),
            r_sat=(p["Tsat"][-1] - t_in) / p["dT_rise"])
    out["bench"]["mixed_Tw"] = read_cols(21, "l_combine", "mixed")[3]
    out["bench"]["mixed_onb"] = read_cols(21, "l_combine", "mixed")[4]
    out["ours"]["mixed_Tw"] = read_cols(21, "l_combine", "trap mixed")[3]
    out["ours"]["mixed_onb"] = read_cols(21, "l_combine", "trap mixed")[4]
    out["ours"]["Tw_no_eng"] = read_cols(21, "l_cores", "trap x1.0")[2]
    # why the two walls differ: first our axial shape (H_e) with the
    # benchmark's radial-local factor, then our radial-local factors
    mid = max(c21.factored(s_wt, one, one, one)["Tw"])
    out["split"] = dict(mid=mid, axial=mid - out["bench"]["Tw"],
                        radial=out["ours"]["Tw"] - mid)
    out["factors"] = dict(F_film=f["F_film"], F_rise=f["F_rise"],
                          F_E=f["F_E"], F_z=f["F_z"], F_RL=spec["F_RL"],
                          F_z_spec=spec["F_z"])
    return out


# [start: balance]
def balance(power_w: float, w_kg_s: float, cp: float) -> float:
    """Coolant rise of a stream that carries all the power: P/(W cp)."""
    return power_w / (w_kg_s * cp)
# [end: balance]


def excess(h20: dict, w_el: float, w_inner: float) -> dict:
    """Where the element water goes that 551 inner channels do not carry
    (kg/s): the control elements (wide absorber slots, 17 fuelled plates) and
    the standard elements (outer channels, 23 plates). Element volume flows
    of Ch 20 are scaled to the element mass flow."""
    q_s, q_c = h20["q_std_element_m3_h"], h20["q_ctl_element_m3_h"]
    per = w_el / (N_STD * q_s + N_CTL * q_c)              # kg/s per m3/h
    n_s, n_c = (int(R("hrr.plates_standard")),
                int(R("hrr.plates_control")))
    assert N_STD * n_s + N_CTL * n_c == N_PLATE_CH
    ctl = N_CTL * (q_c * per - n_c * w_inner)
    std = N_STD * (q_s * per - n_s * w_inner)
    return dict(ctl=ctl, std=std, total=ctl + std, share=ctl / (ctl + std))


def solve() -> dict:
    h19, h20, h21 = handover(19), handover(20), handover(21)
    c20 = load(20, "common")
    w = c20.water(c20.T_IN)
    cp, rho, power = w["cp"], w["rho"], c20.POWER
    # task 1: heat source
    area = h19["heated_area_m2"]
    p_plate = h19["qpp_mean_W_m2"] * area
    # flow bases
    share_el = 1.0 - h20["bypass_fraction"]                # of the loop flow
    w_el = share_el * c20.W_NOM                            # kg/s
    w19 = N_PLATE_CH * h19["W_channel_kg_s"]
    rises = {"loop": balance(power, c20.W_NOM, cp),
             "elements": balance(power, w_el, cp),
             "ch19": h19["mean_channel_rise_K"]}
    v = {"inner": h20["v_channel_m_s"], "equal": h20["v_551_estimate_m_s"],
         "ch22": read_kv(22, "l_lowflow_a",
                         "  bundle velocity at the Ch 20 property temperature"),
         "ctl": h20["v_ctl_fuel_channel_m_s"],
         "outer": h20["v_outer_channel_m_s"]}
    # task 2: plate temperatures
    plates = {}
    for name in ("mean plate", "spec hot plate", "ANL limiting plate"):
        plates[name] = {k: h19["plates"][name][k]
                        for k in ("F_RL", "F_z", "q0_W_m2", "T_out_C",
                                  "T_wall_max_C", "T_meat_max_C")}
    factor_hot = h21["dT_rise_hot_K"] / h19["mean_channel_rise_K"]
    # hot channel on three flow bases (Ch 21 builds it on the inner channel)
    flow_q = h20["flow_ratio_hot"]                    # Ch 20 WE 20-4
    hot = {"inner": h21["dT_rise_hot_K"],
           "element": h21["dT_rise_hot_K"] * w19 / w_el,
           "ch20": h21["dT_rise_hot_K"] / flow_q}
    # Ch 21 WE 21-1: local values at the hottest wall point
    loc = {"z": read_kv(21, "we1_superheat", "position z from the inlet"),
           "bulk": read_kv(21, "we1_superheat", "bulk temperature T_b"),
           "q": read_kv(21, "we1_superheat", "heat flux through the clad"),
           "h": read_cols(21, "we1_superheat", "DB")[0],
           "film": read_cols(21, "we1_superheat", "DB")[1]}
    sp = h19["plates"]["spec hot plate"]
    s_w, he = sp["s_wall_max_m"], sp["He_m"]
    q19 = sp["q0_W_m2"] * math.cos(math.pi * s_w / he)
    film19 = q19 / h19["h_W_m2K"]
    loc19 = {"s": s_w, "q": q19, "film": film19,
             "bulk": sp["T_wall_max_C"] - film19}
    # pressure drop split: Ch 20 form loss against Ch 22 (U-210)
    fr20 = h20["dp_friction_channel_Pa"] / 1e3
    fr22 = read_kv(22, "l_lowflow_a", "friction loss of the 551-channel "
                   "bundle")
    core = h20["dp_core_Pa"] / 1e3
    dp = {"core": core, "fr20": fr20, "fr22": fr22, "form20": core - fr20,
          "form22": core - fr22}
    # task 3: margins (Ch 21 printed ratios, kept as ratios)
    lad = {
        "Ch 20 v": read_cols(21, "l_margins", "flux, bulk, film; Ch 20 v"),
        "551 v": read_cols(21, "l_margins", "flux, bulk, film; 551-ch. v"),
        "551 v, no bulk": read_cols(21, "l_margins",
                                    "flux and film only; 551-ch. v"),
    }
    anl = read_cols(21, "l_margins",
                    "ONB margin, DNB margin (Mirshak) ..")
    mixed = read_cols(21, "l_combine", "mixed")
    spec = read_cols(21, "l_combine", "spec 1.2")
    return dict(h19=h19, h20=h20, h21=h21, rho=rho, cp=cp, power=power,
                hot=hot, loc=loc, loc19=loc19, dp=dp, flow_q=flow_q,
                p_plate=p_plate, area=area, share_el=share_el, w_el=w_el, w19=w19,
                exc=excess(h20, w_el, h19["W_channel_kg_s"]),
                w_nom=c20.W_NOM, rises=rises, v=v, plates=plates,
                factor_hot=factor_hot, lad=lad, anl=anl, mixed=mixed,
                spec=spec, two=two_channels())


def report(d: dict) -> Report:
    h19, h20, h21 = d["h19"], d["h20"], d["h21"]
    r = Report()
    r.line("DS-III tasks 1-3: heat source, flow, temperatures, margins")
    r.line()
    r.line("(a) Heat source (Ch 19 hand-over)")
    r.kv("deposit share in the plates", h19["deposit_share_plate"], ".3f")
    r.kv("mean plate flux, plate share", h19["qpp_mean_W_m2"] / 1e4, ".3f",
         "W/cm2")
    r.kv("mean plate flux, all power", h19["qpp_mean_all_power_W_m2"] / 1e4,
         ".3f", "W/cm2")
    r.kv("heated area", d["area"], ".4f", "m2")
    r.kv("check: flux x area", d["p_plate"] / 1e6, ".4f", "MW")
    r.kv("spec product 1.4 x 1.5 x 1.2", h19["spec_product"], ".2f")
    r.kv("spec hot-spot flux", h19["qpp_spec_hot_spot_W_m2"] / 1e4, ".2f",
         "W/cm2")
    r.line()
    r.line("(b) Flow basis and the energy balance (10 MW, 38 C inlet)")
    r.kv("water at 38 C: rho", d["rho"], ".3f", "kg/m3")
    r.kv("water at 38 C: cp", d["cp"], ".1f", "J/(kg K)")
    r.kv("loop flow 1000 m3/h", d["w_nom"], ".2f", "kg/s")
    r.kv("flow through the elements (Ch 20)", d["w_el"], ".2f", "kg/s")
    r.kv("551 x Ch 19 channel flow", d["w19"], ".2f", "kg/s")
    r.kv("Ch 19 channel flow / element flow", d["w19"] / d["w_el"], ".4f")
    r.kv("Ch 19 flow below element flow, base elements",
         pct_of(d["w19"], d["w_el"]), "+.2f", "%")
    r.kv("Ch 20 bypass fraction", 100 * h20["bypass_fraction"], ".2f", "%")
    ex = d["exc"]
    r.kv("element water not in 551 inner channels", ex["total"], ".1f",
         "kg/s")
    r.kv("  of it in the 4 control elements", ex["ctl"], ".1f", "kg/s")
    r.kv("  of it in the 21 standard elements", ex["std"], ".1f", "kg/s")
    r.kv("  share of the control elements", 100 * ex["share"], ".0f", "%")
    rr = d["rises"]
    r.table(["rise of the stream that takes all 10 MW", "K"],
            [["loop flow 1000 m3/h (Ch 22 nominal)", rr["loop"]],
             ["flow through the elements (Ch 20)", rr["elements"]],
             ["551 mean channels of Ch 19", rr["ch19"]]],
            ["", ".3f"])
    r.kv("Ch 19 rise above element rise, base element rise",
         pct_of(rr["ch19"], rr["elements"]), "+.2f", "%")
    r.kv("Ch 19 rise above loop rise, base loop rise",
         pct_of(rr["ch19"], rr["loop"]), "+.2f", "%")
    r.kv("Ch 19 label: flow in the channels (Ch 20)", d["w19"], ".2f",
         "kg/s")
    r.kv("  what Ch 20's element flow is", d["w_el"], ".2f", "kg/s")
    r.kv("Ch 20 hot/nominal channel flow Q_h/Q_n (WE 20-4)", d["flow_q"],
         ".4f")
    r.kv("Ch 20 coolant-rise factor 1/(Q_h/Q_n)", 1 / d["flow_q"], ".4f")
    r.kv("  that factor x element rise", rr["elements"] / d["flow_q"], ".3f",
         "K")
    hh = d["hot"]
    r.table(["hot channel (1.4 x 1.2 of the mean) on flow basis", "rise K",
             "outlet C"],
            [["inner channel 0.4511 kg/s (Ch 21, as built)", hh["inner"],
              38 + hh["inner"]],
             ["element mean (a flow-basis mix)", hh["element"],
              38 + hh["element"]],
             ["Ch 20 narrowed hot channel (Q_h/Q_n)", hh["ch20"],
              38 + hh["ch20"]]], ["", ".2f", ".2f"])
    dpp = d["dp"]
    r.kv("core pressure drop (Ch 20)", dpp["core"], ".2f", "kPa")
    r.kv("friction, inner channel (Ch 20)", dpp["fr20"], ".2f", "kPa")
    r.kv("friction, 551-channel bundle (Ch 22)", dpp["fr22"], ".2f", "kPa")
    r.kv("bundle friction above Ch 20, base Ch 20 (velocity basis)",
         pct_of(dpp["fr22"], dpp["fr20"]), "+.1f", "%")
    r.kv("form loss, Ch 20 (core minus friction)", dpp["form20"], ".2f",
         "kPa")
    r.kv("form loss, Ch 22 (core minus friction)", dpp["form22"], ".2f",
         "kPa")
    r.kv("Ch 22 form below Ch 20, base Ch 20", pct_of(dpp["form22"],
         dpp["form20"]), "+.1f", "%")
    r.line()
    r.line("(c) One channel velocity read through three bases")
    v = d["v"]
    r.table(["velocity", "m/s"],
            [["inner channel, network solution (Ch 20, owner)", v["inner"]],
             ["control element fuel channel (Ch 20)", v["ctl"]],
             ["shared outer channel (Ch 20)", v["outer"]],
             ["1000 m3/h / (551 channels) (Ch 20 estimate)", v["equal"]],
             ["bundle velocity printed by Ch 22", v["ch22"]]],
            ["", ".3f"])
    sh = d["w_el"] / d["w_nom"]
    mean_el = v["equal"] * sh
    r.kv("elements' share of the nominal loop flow", sh, ".4f")
    r.kv("equal share x that share (element mean)", mean_el, ".3f", "m/s")
    r.kv("inner channel / element mean", v["inner"] / mean_el, ".4f")
    r.kv("check: equal share x share x ratio", v["equal"] * sh
         * v["inner"] / mean_el, ".3f", "m/s")
    r.kv("equal share above inner, base inner",
         pct_of(v["equal"], v["inner"]), "+.2f", "%")
    r.kv("inner below equal share, base equal share",
         pct_of(v["inner"], v["equal"]), "+.2f", "%")
    r.kv("Ch 22 above Ch 20 estimate, base Ch 20 estimate",
         pct_of(v["ch22"], v["equal"]), "+.2f", "%")
    r.kv("h mean, Ch 20 velocity (Ch 19, 21)",
         h21["h_mean_ch20_W_m2K"], ".0f", "W/(m2 K)")
    r.kv("h mean, equal share velocity (Ch 21)",
         h21["h_mean_v551_W_m2K"], ".0f", "W/(m2 K)")
    r.kv("h equal share above h Ch 20, base h Ch 20",
         pct_of(h21["h_mean_v551_W_m2K"], h21["h_mean_ch20_W_m2K"]),
         "+.2f", "%")
    r.kv("exponent d ln h / d ln v", __import__("math").log(
        h21["h_mean_v551_W_m2K"] / h21["h_mean_ch20_W_m2K"])
        / __import__("math").log(v["equal"] / v["inner"]), ".3f")
    r.line()
    r.line("(d) Plate temperatures, spec factors (Ch 19 hand-over, Ch 21)")
    rows = [[n, p["F_RL"], p["F_z"], p["q0_W_m2"] / 1e4, p["T_out_C"],
             p["T_wall_max_C"], p["T_meat_max_C"]]
            for n, p in d["plates"].items()]
    r.table(["plate", "F_RL", "F_z", "q0", "T_out", "T_wall", "T_meat"],
            rows, ["", ".3f", ".3f", ".2f", ".2f", ".2f", ".2f"])
    r.line("units: q0 W/cm2, temperatures C (maxima along the plate)")
    r.kv("Ch 21 hot channel rise / Ch 19 mean rise", d["factor_hot"], ".4f")
    r.kv("Ch 21 hot channel outlet", h21["T_out_hot_C"], ".2f", "C")
    r.kv("Ch 21 wall maximum, spec factors", h21["Tw_max_C"], ".2f", "C")
    r.kv("Ch 21 wall maximum, mixed method", h21["mixed_Tw_max_C"], ".2f",
         "C")
    r.kv("Ch 19 spec hot plate wall maximum",
         d["plates"]["spec hot plate"]["T_wall_max_C"], ".2f", "C")
    lc, l19 = d["loc"], d["loc19"]
    r.kv("Ch 21 local point z from the inlet", lc["z"], ".1f", "cm")
    r.kv("Ch 19 local point s from the midplane", 100 * l19["s"], ".2f",
         "cm")
    r.table(["wall decomposition", "Ch 19 spec", "Ch 21 spec", "diff"],
            [["bulk water, C", l19["bulk"], lc["bulk"],
              lc["bulk"] - l19["bulk"]],
             ["local flux, kW/m2", l19["q"] / 1e3, lc["q"], lc["q"]
              - l19["q"] / 1e3],
             ["film coefficient h, W/(m2 K)", d["h19"]["h_W_m2K"], lc["h"],
              lc["h"] - d["h19"]["h_W_m2K"]],
             ["film drop q/h, K", l19["film"], lc["film"],
              lc["film"] - l19["film"]]], ["", ".2f", ".2f", "+.2f"])
    r.kv("wall difference = bulk + film", (lc["bulk"] - l19["bulk"])
         + (lc["film"] - l19["film"]), ".3f", "K")
    r.kv("Ch 21 peak flux / Ch 19 spec hot plate q0",
         h21["q_peak_W_m2"] / d["plates"]["spec hot plate"]["q0_W_m2"],
         ".4f")
    r.kv("Ch 21 wall above Ch 19 wall (spec), K",
         h21["Tw_max_C"] - d["plates"]["spec hot plate"]["T_wall_max_C"],
         ".2f", "K")
    r.line()
    r.line("(e) Margins as ratios (Ch 21 printed outputs)")
    r.kv("ONB power ratio, spec factors", h21["onb_power_ratio"], ".3f")
    r.kv("ONB power ratio, mixed method", h21["mixed_onb_power_ratio"],
         ".3f")
    r.kv("OFI power ratio (Whittle-Forgan)", h21["ofi_power_ratio"], ".3f")
    r.kv("CHF ratio, Mirshak", h21["chfr_mirshak"], ".3f")
    r.kv("CHF ratio, Sudo-Kaminaga", h21["chfr_sudo_kaminaga"], ".3f")
    r.kv("ANL published ONB ratio, DNB ratio", d["anl"][0], ".2f")
    r.kv("  (second value, DNB ratio)", d["anl"][1], ".2f")
    r.table(["ANL factors, factors placed as", "v m/s", "ONB", "CHFR M"],
            [["flux, bulk, film; Ch 20 velocity"] + d["lad"]["Ch 20 v"],
             ["flux, bulk, film; equal-share velocity"]
             + d["lad"]["551 v"]], ["", ".3f", ".3f", ".3f"])
    on20, on551 = d["lad"]["Ch 20 v"][1], d["lad"]["551 v"][1]
    r.kv("ONB ratio, equal-share v above Ch 20 v, base Ch 20 v",
         pct_of(on551, on20), "+.2f", "%")
    r.kv("this model ONB below ANL 1.58, base ANL",
         pct_of(on20, d["anl"][0]), "+.2f", "%")
    r.kv("spec ONB / mixed ONB", h21["onb_power_ratio"]
         / h21["mixed_onb_power_ratio"], ".3f")
    r.line()
    r.line("(f) The two hot channels at their hottest wall point (Ch 21)")
    b, o = d["two"]["bench"], d["two"]["ours"]
    keys = [("z from the inlet, cm", "z", 1, ".1f"),
            ("peak flux, kW/m2", "qmax", 1e-3, ".1f"),
            ("local flux, kW/m2", "q", 1e-3, ".1f"),
            ("bulk water, C", "Tb", 1, ".2f"),
            ("h, W/(m2 K)", "h", 1, ".0f"), ("film drop, K", "film", 1, ".2f"),
            ("wall, C", "Tw", 1, ".2f"), ("water rise, K", "rise", 1, ".2f"),
            ("outlet, C", "T_out", 1, ".2f"),
            ("T_sat at the outlet, C", "Tsat_out", 1, ".2f"),
            ("gap to ONB, K", "gap", 1, ".2f"),
            ("ONB power ratio", "onb", 1, ".3f"),
            ("  hand 1 + gap/(Tw - Tin)", "onb_hand", 1, ".3f"),
            ("OFI power ratio", "ofi", 1, ".3f"),
            ("  hand R (Tsat,out - Tin)/rise", "ofi_hand", 1, ".3f"),
            ("CHF flux ratio, Mirshak", "mirshak", 1, ".2f"),
            ("CHF flux ratio, S-K", "sk", 1, ".2f"),
            ("power ratio, outlet saturation", "r_sat", 1, ".2f"),
            ("mixed method: wall, C", "mixed_Tw", 1, ".2f"),
            ("mixed method: ONB", "mixed_onb", 1, ".3f")]
    r.table(["quantity", "benchmark", "our core"],
            [[lab, format(b[k] * f, s), format(o[k] * f, s)]
             for lab, k, f, s in keys], ["", "", ""])
    r.kv("Whittle-Forgan R (heated diameter, eta 32.5)", b["R"], ".4f")
    r.kv("wall difference = water + film", o["Tw"] - b["Tw"], ".2f", "K")
    r.kv("  water part", o["Tb"] - b["Tb"], ".2f", "K")
    r.kv("  film part", o["film"] - b["film"], ".2f", "K")
    sp2 = d["two"]["split"]
    r.kv("benchmark radial-local factor with our axial shape: wall",
         sp2["mid"], ".2f", "C")
    r.kv("  axial shape 1.5 -> 1.311", sp2["axial"], "+.2f", "K")
    r.kv("  radial-local factor 1.4 -> 2.10 and 1.9", sp2["radial"], "+.2f",
         "K")
    r.kv("S-K flux ratio at the lower data bound (-33 %), our core",
         SK_LOW * o["sk"], ".2f")
    r.kv("  benchmark factors", SK_LOW * b["sk"], ".2f")
    r.kv("our core without 1.2: wall", o["Tw_no_eng"], ".2f", "C")
    return r


def main():
    d = solve()
    report(d).save("companion/ch24/expected/ds3_flow.txt")


if __name__ == "__main__":
    main()
