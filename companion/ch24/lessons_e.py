"""Chapter 24, group e (corrosion and the oxide layer): outputs of lessons
e-corrosion, e-kinetics, e-griess, e-penalty and plot data of figures
ch24-growth and ch24-oxide-axial.

Thermal state (A-462, final since 2026-11-30): read by name from the owner
hand-overs - mean plate from Chapter 19 (plate flux, mean-channel rise) with
the Chapter 20/21 mean film coefficient; hot spot from Chapter 21 (benchmark
factors 1.4 x 1.5 x 1.2 on the hot-channel power, D-913a), bulk water at half
the hot-channel rise (A-477); the mixed method (D-913c, the book's reference)
changes only the wall temperature. Chapter 13's provisional state is kept as
a comparison (out["state_prov"]).

    python companion/ch24/lessons_e.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, write_csv, model, ch13_thermal, ds2_year, nuc, \
    owner_handover

K0 = 273.15


def oxide_k() -> float:
    v, _ = R("materials19.oxide_k_btu")
    return v * R("materials19.btu_conversion")


def thermal_state() -> dict[str, float]:
    """FINAL mean-plate and hot-spot state, read from the owner hand-overs."""
    h19, h21 = owner_handover(19), owner_handover(21)
    t_in = R("hrr.inlet_temperature")
    fb = float(R("ch24.ds3_oxide_state")["bulk_rise_fraction"])    # A-477
    q_mean = h19["qpp_mean_W_m2"]
    h = h21["h_mean_ch20_W_m2K"]
    tb_mid = t_in + h19["mean_channel_rise_K"] / 2.0
    tb_hot = t_in + fb * h21["dT_rise_hot_K"]
    spec = h19["plates"]["spec hot plate"]
    return {"t_in": t_in, "q_mean": q_mean, "q_hot": h21["q_peak_W_m2"], "h": h,
            "h_hot": h21["h_midplane_W_m2K"],
            "tb_mid": tb_mid, "tb_hot": tb_hot,
            "ts_mean": tb_mid + q_mean / h, "ts_hot": h21["Tw_max_C"],
            "ts_mixed": h21["mixed_Tw_max_C"],
            "fr": spec["F_RL"], "fz": spec["F_z"], "fe": R("hrr.hcf_engineering"),
            "dT_core": h19["mean_channel_rise_K"], "dT_hot": h21["dT_rise_hot_K"],
            "He_hot_m": spec["He_m"], "v": h21["v_hot_channel_m_s"]}


def provisional_state() -> dict[str, float]:
    """Provisional mean-plate and hot-spot surface temperatures (Chapter 13),
    kept only as the comparison base of the final state."""
    t = ch13_thermal()
    t_in = R("hrr.inlet_temperature")
    fr, fz, fe = R("hrr.hcf_radial_local"), R("hrr.hcf_axial"), R("hrr.hcf_engineering")
    q_mean = t["q_mean_kW_m2"] * 1e3          # W/m2 (all of P over the plates)
    q_hot = q_mean * fr * fz * fe
    h = t["h_W_m2K"]
    tb_mid = t_in + t["dT_core_K"] / 2.0
    tb_hot = t_in + fr * t["dT_core_K"] / 2.0  # hot channel, mid-height
    return {"t_in": t_in, "q_mean": q_mean, "q_hot": q_hot, "h": h,
            "tb_mid": tb_mid, "tb_hot": tb_hot,
            "ts_mean": tb_mid + q_mean / h, "ts_hot": tb_hot + q_hot / h,
            "fr": fr, "fz": fz, "fe": fe, "dT_core": t["dT_core_K"], "v": t["v_m_s"]}


def corrosion() -> Report:
    r = Report()
    r.line("Lesson e-corrosion: Faraday's law and the oxide volume")
    m_al = nuc()["atomic_weight"]["Al"]["value"]
    rho = R("materials06.density_Al")
    for i_ua in (0.1, 1.0, 10.0):
        r.kv(f"recession at {i_ua:g} uA/cm2", model.faraday_recession_um_per_a(
            i_ua * 1e-6, m_al, 3, rho), ".3f", "um/a")
    f = R("materials24.griess_facts")
    m_boe = m_al + 15.999 + 15.999 + 1.008     # AlO(OH)
    pb = model.pilling_bedworth(m_boe, f["rho_boehmite"], 1, m_al, rho)
    r.kv("molar mass of boehmite AlO(OH)", m_boe, ".2f", "g/mol")
    r.kv("oxide volume per Al volume (PB)", pb, ".3f")
    r.kv("Griess: oxide per penetration", f["oxide_per_penetration"], ".2f")
    r.kv("PB x retained fraction 0.70", pb * f["retained_fraction"], ".3f")
    return r


def kinetics() -> Report:
    r = Report()
    r.line("Lesson e-kinetics: growth laws x^m = x0^m + m k t")
    g = R("materials24.griess")
    pw = R("materials24.pawel")
    m_g = 1.0 / g["p"]
    m_p = 1.0 + pw["n"]
    r.kv("Griess: m = 1/p", m_g, ".4f")
    r.kv("Pawel: m = 1 + n", m_p, ".4f")
    rows = []
    for name, m in (("linear", 1.0), ("Griess", m_g), ("Pawel", m_p),
                    ("parabolic", 2.0), ("cubic", 3.0)):
        rows.append([name, m, 2.0 ** m, 1.0 / m])
    r.table(["law", "m", "t(2x)/t(x)", "x ~ t^(1/m)"], rows, ["", ".3f", ".3f", ".3f"])
    # Arrhenius factor of the Griess law between 50 and 80 C
    f = math.exp(-g["b_K"] / (80 + K0)) / math.exp(-g["b_K"] / (50 + K0))
    r.kv("Griess thickness ratio 80 C / 50 C", f, ".3f")
    r.kv("Griess activation energy b k_B", g["b_K"] * model.K_B, ".4f", "eV")
    r.kv("Pawel activation energy b k_B", pw["b_K"] * model.K_B, ".4f", "eV")
    return r


def griess_hrr() -> tuple[Report, dict]:
    s = thermal_state()
    sp = provisional_state()
    y = ds2_year()
    g = R("materials24.griess")
    pw = R("materials24.pawel")
    k_ox = oxide_k()
    cyc_h = y["fpd_per_cycle"] * 24.0
    res_fpd = y["discharge_pct"] / y["step_pct"] * y["fpd_per_cycle"]
    res_h = res_fpd * 24.0
    r = Report()
    r.line("Lesson e-griess: oxide on the HRR plates (final thermal state, Ch 19-21)")
    r.kv("mean heat flux q'' (Ch 19 plates)", s["q_mean"] / 1e4, ".2f", "W/cm2")
    r.kv("hot-spot flux q'' (Ch 21, 1.4 x 1.5 x 1.2)", s["q_hot"] / 1e4, ".2f", "W/cm2")
    r.kv("film coefficient h (Ch 20/21 mean)", s["h"], ".0f", "W/(m2 K)")
    r.kv("mean plate: T_b mid-height", s["tb_mid"], ".2f", "C")
    r.kv("mean plate: T_s = T_b + q''/h", s["ts_mean"], ".2f", "C")
    r.kv("hot spot: T_b (half the hot rise)", s["tb_hot"], ".2f", "C")
    r.kv("hot spot: T_s (Ch 21 wall maximum)", s["ts_hot"], ".2f", "C")
    r.kv("hot spot, mixed method: T_s", s["ts_mixed"], ".2f", "C")
    r.kv("Griess validity: q'' from", g["q_valid_MW_m2"][0], ".2f", "MW/m2")
    r.kv("HRR hot-spot q''", s["q_hot"] / 1e6, ".3f", "MW/m2")
    r.kv("  Griess extrapolated in flux by", g["q_valid_MW_m2"][0] / (s["q_hot"] / 1e6), ".2f", "x")
    r.kv("hot cycle at power (DS-II)", cyc_h, ".1f", "h")
    r.kv("fuel residence at power", res_h, ".0f", "h")
    rows = []
    out = {}
    for label, ts in (("mean", s["ts_mean"]), ("hot", s["ts_hot"]), ("mixed", s["ts_mixed"])):
        for a, ph in zip(g["a_mil"], g["pH"]):
            x1 = model.griess_thickness_um(cyc_h, ts + K0, a, g["p"], g["b_K"])
            xr = model.griess_thickness_um(res_h, ts + K0, a, g["p"], g["b_K"])
            rows.append([label, ph, x1, xr])
            out[(label, ph)] = (x1, xr)
    r.table(["plate", "pH", "1 cycle um", "residence um"], rows, ["", "", ".2f", ".2f"])
    # Pawel at the same places (coolant temperature, local flux)
    for label, tb, q in (("mean", s["tb_mid"], s["q_mean"]), ("hot", s["tb_hot"], s["q_hot"])):
        xp = model.pawel_thickness_um(res_h, tb + K0, q / 1e6, 0.0, pw["n"], pw["k0"], pw["b_K"],
                                      pw["flux_coeff_K_per_MW_m2"])
        r.kv(f"Pawel, {label}: residence", xp, ".3f", "um")
        out[("pawel", label)] = xp
    r.kv("Pawel validity: velocity from", pw["v_valid_m_s"][0], ".0f", "m/s")
    r.kv("HRR channel velocity (Ch 20/21)", s["v"], ".3f", "m/s")
    r.kv("  Pawel extrapolated in velocity by", pw["v_valid_m_s"][0] / s["v"], ".2f", "x")
    r.kv("HRR channel velocity (Ch 13)", sp["v"], ".2f", "m/s")
    # sensitivity to 10 K, each relation at the hot-spot inputs it uses
    xg0 = out[("hot", "5.7-7.0")][1]
    xg1 = model.griess_thickness_um(res_h, s["ts_hot"] + 10.0 + K0, g["a_mil"][1], g["p"], g["b_K"])
    r.kv("10 K: Griess, T_s 79.5 -> 89.5 C, life ratio", xg1 / xg0, ".3f")
    xp0 = out[("pawel", "hot")]
    xp1 = model.pawel_thickness_um(res_h, s["tb_hot"] + 10.0 + K0, s["q_hot"] / 1e6, 0.0, pw["n"],
                                   pw["k0"], pw["b_K"], pw["flux_coeff_K_per_MW_m2"])
    r.kv("10 K: Pawel, water +10 K at hot-spot flux, ratio", xp1 / xp0, ".3f")
    # the band: Griess / Pawel at the final state (Griess on the Pawel base)
    for lab, i in (("1 cycle", 0), ("life", 1)):
        r.kv(f"Griess / Pawel, hot spot, {lab}", out[("hot", "5.7-7.0")][i] / (
            out[("pawel", "hot")] if i else model.pawel_thickness_um(
                cyc_h, s["tb_hot"] + K0, s["q_hot"] / 1e6, 0.0, pw["n"], pw["k0"],
                pw["b_K"], pw["flux_coeff_K_per_MW_m2"])), ".0f")
    # provisional Ch 13 state for comparison (base: provisional)
    xg_p = model.griess_thickness_um(res_h, sp["ts_hot"] + K0, g["a_mil"][1], g["p"], g["b_K"])
    r.line("Comparison with the provisional state (Ch 13), base provisional")
    r.kv("provisional hot spot: T_s", sp["ts_hot"], ".2f", "C")
    r.kv("provisional hot spot: Griess life", xg_p, ".2f", "um")
    xf = out[("hot", "5.7-7.0")][1]
    r.kv("final Griess life vs provisional", (xf / xg_p - 1) * 100, "+.2f", "%")
    r.kv("provisional Griess life vs final, base final", (xg_p / xf - 1) * 100, "+.2f", "%")
    r.kv("mixed Griess life vs provisional", (out[("mixed", "5.7-7.0")][1] / xg_p - 1) * 100, "+.1f", "%")
    r.kv("mixed Griess life vs final spec", (out[("mixed", "5.7-7.0")][1] / out[("hot", "5.7-7.0")][1] - 1) * 100, "+.1f", "%")
    slope = g["b_K"] / (sp["ts_hot"] + K0) ** 2
    r.kv("slope d ln x / dT = b / T^2 (provisional T)", slope, ".4f", "1/K")
    dtw = s["ts_hot"] - sp["ts_hot"]
    r.kv("  wall change, final - provisional", dtw, "+.2f", "K")
    r.kv("  linear estimate slope x wall change", slope * dtw * 100, "+.2f", "%")
    r.kv("  exponential estimate exp(...) - 1", (math.exp(slope * dtw) - 1) * 100, "+.2f", "%")
    r.line("Reference method (mixed, D-913c) at the hot spot, Griess pH 5.7-7")
    r.kv("reference method: Griess one cycle", out[("mixed", "5.7-7.0")][0], ".2f", "um")
    r.kv("reference method: Griess life", out[("mixed", "5.7-7.0")][1], ".2f", "um")
    # hand check of the first day (Griess, hot spot, pH 5.7-7)
    x_day = model.griess_thickness_um(24.0, s["ts_hot"] + K0, g["a_mil"][1], g["p"], g["b_K"])
    r.kv("hand check: hot spot after 24 h", x_day, ".3f", "um")
    out["k_ox"] = k_ox
    out["state"] = s
    out["state_prov"] = sp
    out["res_h"] = res_h
    out["cyc_h"] = cyc_h
    return r, out


def feedback(out: dict) -> Report:
    """Teaching variant (A-463): Griess constants with the Arrhenius
    temperature taken at the oxide-metal interface T_s + q'' x / k."""
    s = out["state"]
    g = R("materials24.griess")
    k_ox = out["k_ox"]
    a = g["a_mil"][1]
    days = np.linspace(0.0, out["res_h"] / 24.0, 41)
    rate = (lambda x, tk: model.griess_rate_um_h(x, tk, a, g["p"], g["b_K"]) * 24.0)
    x_nf = model.oxide_history(rate, 1e-4, days, s["ts_hot"], s["q_hot"] / 1e4, k_ox, False, 50)
    x_fb = model.oxide_history(rate, 1e-4, days, s["ts_hot"], s["q_hot"] / 1e4, k_ox, True, 50)
    r = Report()
    r.line("Lesson e-griess: feedback through the oxide-metal temperature")
    r.kv("oxide conductivity (Griess 1961)", k_ox, ".3f", "W/(m K)")
    r.kv("no feedback (T = T_s): residence", x_nf[-1], ".2f", "um")
    r.kv("with feedback (T = T_i): residence", x_fb[-1], ".2f", "um")
    r.kv("ratio", x_fb[-1] / x_nf[-1], ".3f")
    r.kv("oxide drop at the end, no feedback", model.oxide_dt(s["q_hot"] / 1e4, x_nf[-1], k_ox), ".2f", "K")
    r.kv("oxide drop at the end, feedback", model.oxide_dt(s["q_hot"] / 1e4, x_fb[-1], k_ox), ".2f", "K")
    write_csv("diagrams/data/ch24-growth.csv", ["days", "griess", "feedback", "pawel"],
              [[d, a1, b1, model.pawel_thickness_um(d * 24.0, s["tb_hot"] + K0, s["q_hot"] / 1e6)]
               for d, a1, b1 in zip(days, x_nf, x_fb)])
    return r


def penalty(out: dict) -> Report:
    """Axial distribution of the oxide and its temperature drop along the
    hot plate (chopped cosine, downward flow) - final thermal state."""
    s = out["state"]
    g = R("materials24.griess")
    k_ox = out["k_ox"]
    h_act = R("hrr.active_height") / 10.0       # cm
    ht = s["He_hot_m"] * 100.0                     # Ch 19 spec hot plate H_e, cm
    zs = np.linspace(-h_act / 2, h_act / 2, 61)    # z = +30 is the top (inlet)
    shape = np.cos(math.pi * zs / ht)
    f_av = (2 * ht / (math.pi * h_act)) * math.sin(math.pi * h_act / (2 * ht))
    q_peak = s["q_hot"]                              # Ch 21 hot-plate peak flux
    s0 = math.sin(math.pi * h_act / (2 * ht))
    dT_ch = s["dT_hot"]                              # Ch 21 hot-channel rise
    tb = s["t_in"] + dT_ch / 2.0 * (s0 - np.sin(math.pi * zs / ht)) / s0
    q = q_peak * shape
    film = q / s["h_hot"]
    raw_max = float((tb + film).max())
    # one maximum of one quantity: scale the film drop so that the profile's
    # largest wall temperature is Chapter 21's hot-spot value (P6)
    lo, hi = 0.5, 1.5
    for _ in range(60):
        c = 0.5 * (lo + hi)
        lo, hi = (c, hi) if float((tb + c * film).max()) < s["ts_hot"] else (lo, c)
    c_film = 0.5 * (lo + hi)
    ts = tb + c_film * film
    xr = np.array([model.griess_thickness_um(out["res_h"], t + K0, g["a_mil"][1], g["p"], g["b_K"])
                   for t in ts])
    dt = np.array([model.oxide_dt(qq / 1e4, x, k_ox) for qq, x in zip(q, xr)])
    i_x, i_dt = int(np.argmax(xr)), int(np.argmax(dt))
    r = Report()
    r.line("Lesson e-penalty: oxide along the hot plate (Griess pH 5.7-7)")
    r.kv("extrapolated height H~", ht, ".1f", "cm")
    r.kv("axial peak/average of the cosine", 1.0 / f_av, ".4f")
    r.kv("hot-plate peak flux", q_peak / 1e4, ".2f", "W/cm2")
    r.kv("hot-channel coolant rise", dT_ch, ".2f", "K")
    r.kv("largest T_s, unscaled cosine profile", raw_max, ".2f", "C")
    r.kv("  Ch 21 wall maximum (local h)", s["ts_hot"], ".2f", "C")
    r.kv("film drop scaled by", c_film, ".4f")
    r.kv("largest T_s of this profile", float(ts.max()), ".2f", "C")
    r.kv("largest T_s at z", zs[int(np.argmax(ts))], ".1f", "cm")
    r.kv("largest oxide at z", zs[i_x], ".1f", "cm")
    r.kv("largest oxide", xr[i_x], ".2f", "um")
    r.kv("largest oxide drop at z", zs[i_dt], ".1f", "cm")
    r.kv("largest oxide drop", dt[i_dt], ".2f", "K")
    r.kv("oxide at the inlet (top)", xr[-1], ".2f", "um")
    r.kv("oxide at the outlet (bottom)", xr[0], ".2f", "um")
    write_csv("diagrams/data/ch24-oxide-axial.csv", ["z", "ts", "x_um", "dT"],
              [[z, t, x, d] for z, t, x, d in zip(zs, ts, xr, dt)])
    return r


def penalty_table(out: dict) -> Report:
    s = out["state"]
    k_ox = out["k_ox"]
    r = Report()
    r.line("Lesson e-penalty: temperature drop across the oxide q'' x / k_ox")
    rows = []
    for x in (5.0, 10.0, 25.0, 50.0, 75.0):
        rows.append([x, model.oxide_dt(s["q_mean"] / 1e4, x, k_ox),
                     model.oxide_dt(s["q_hot"] / 1e4, x, k_ox)])
    r.table(["x um", "dT mean K", "dT hot K"], rows, [".0f", ".2f", ".2f"])
    pen_sp = R("materials24.pawel_spall")
    r.kv("Pawel spallation observation", pen_sp, ".0f", "K")
    r.kv("x that would give it at the hot spot", pen_sp * k_ox / (s["q_hot"]) * 1e6, ".0f", "um")
    return r


if __name__ == "__main__":
    corrosion().save("companion/ch24/expected/l_corrosion.txt")
    kinetics().save("companion/ch24/expected/l_kinetics.txt")
    rep, out = griess_hrr()
    rep.save("companion/ch24/expected/l_griess.txt")
    feedback(out).save("companion/ch24/expected/l_feedback.txt")
    penalty(out).save("companion/ch24/expected/l_axial.txt")
    penalty_table(out).save("companion/ch24/expected/l_penalty.txt")
