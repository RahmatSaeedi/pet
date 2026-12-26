"""Lessons 21-d: temperatures along the hot channel (l_profile.txt) and the
pressure along a downward channel (l_pressure.txt). Plot data
diagrams/data/ch21-profile.csv. Teaching results - not design values."""
from __future__ import annotations

import math
import os

import common as c
import model
from common import Report, R, write_csv


def pressure_profile(s: dict):
    """Pressure (bar) along the hot channel, inlet at the top, downward
    flow: p(z) = p_in + rho g z - (f/D_h)(rho v^2/2) z. Friction from the
    Blasius factor, properties at the hot-channel midplane bulk temperature
    (the same basis as lesson c-correlations). A hand-check estimate only:
    the chapter's pressure profile is Chapter 20's (read by name)."""
    g = s["geom"]
    p = c.hot_channel(s, n=241)
    T_m = p["Tb"][len(p["z"]) // 2]
    rho, mu = c.props(T_m, "rho"), c.props(T_m, "mu")
    v = s["v_nom"] * s["flow_frac"]
    re = model.reynolds(rho, v, g["Dh"], mu)
    f = model.f_blasius(re)
    grad_f = f / g["Dh"] * 0.5 * rho * v ** 2        # Pa/m
    grad_g = rho * model.G_ACC                       # Pa/m
    p0 = s["p_bar"]
    return (lambda z: p0 + (grad_g - grad_f) * z / 1e5), grad_g, grad_f, f


def profile():
    s = c.reference()
    g = s["geom"]
    p = c.hot_channel(s, n=241)
    rep = Report()
    rep.line("Hot channel at 10 MW, benchmark factors 1.4 x 1.2 (bulk), x 1.5 axial")
    rep.kv("axial shape: extrapolated height H_e", s["He"] * 100, ".2f", "cm")
    rep.kv("  peak / mean", model.cosine_peak_over_mean(g["H"], s["He"]), ".4f")
    rep.kv("source of shape and fuel share", c.ch19()["source"])
    rep.kv("hot-channel coolant rise", p["dT_rise"], ".3f", "K")
    rep.kv("outlet temperature", p["T_out"], ".2f", "C")
    rep.kv("peak heat flux through the clad", max(p["q"]) / 1e3, ".1f", "kW/m2")
    i = max(range(len(p["z"])), key=lambda j: p["Tw"][j])
    rep.kv("maximum wall temperature", p["Tw"][i], ".2f", "C")
    rep.kv("  at z from the inlet", p["z"][i] * 100, ".1f", "cm")
    mid = len(p["z"]) // 2
    dT_film_mid = p["Tw"][mid] - p["Tb"][mid]
    zf = model.zmax_wall(g["H"], s["He"], p["dT_rise"], dT_film_mid)
    rep.kv("  tan rule with constant h", zf * 100, ".1f", "cm")
    rep.kv("wall at the midplane", p["Tw"][mid], ".2f", "C")
    rep.line()
    rows = []
    for k in range(0, 241, 20):
        rows.append([p["z"][k] * 100, p["q"][k] / 1e3, p["Tb"][k], p["h"][k],
                     p["Tw"][k], p["TONB"][k], p["TONB"][k] - p["Tw"][k]])
    rep.table(["z cm", "q kW/m2", "T_b C", "h", "T_w C", "T_ONB C", "gap K"], rows,
              [".1f", ".1f", ".2f", ".0f", ".2f", ".2f", ".2f"])
    j = min(range(len(p["z"])), key=lambda k: p["TONB"][k] - p["Tw"][k])
    rep.kv("smallest T_ONB - T_w", p["TONB"][j] - p["Tw"][j], ".2f", "K")
    rep.kv("  at z", p["z"][j] * 100, ".1f", "cm")
    for nn in (121, 241):
        f = lambda r, nn=nn: c.onb_margin_K(c.hot_channel(s, n=nn, r=r))
        rep.kv(f"mesh check: ONB ratio with {nn} nodes", model.bisect(f, 0.5, 20.0, tol=1e-6), ".4f")
    rep.save("companion/ch21/expected/l_profile.txt")
    write_csv("diagrams/data/ch21-profile.csv",
              ["z_cm", "q_kWm2", "Tb", "Tw", "TONB", "Tsat"],
              [[p["z"][k] * 100, p["q"][k] / 1e3, p["Tb"][k], p["Tw"][k],
                p["TONB"][k], p["Tsat"][k]] for k in range(0, 241, 4)])
    return p


def pressure():
    s = c.reference()
    g = s["geom"]
    h20 = c.ch20()
    fun, gg, gf, f = pressure_profile(s)
    rep = Report()
    rep.line("Pressure along the downward hot channel")
    rep.kv("Ch 20: channel inlet / midplane / outlet",
           f"{h20['p_in']:.4f} / {h20['p_mid']:.4f} / {h20['p_out']:.4f}", unit="bar")
    rep.kv("own estimate: hydrostatic gain rho g", gg / 1e3, ".3f", "kPa/m")
    rep.kv("own estimate: friction (f/D_h) rho v^2/2", gf / 1e3, ".3f", "kPa/m")
    rep.kv("  Blasius f", f, ".5f")
    rep.kv("  at T_b (hot-channel midplane)", c.hot_channel(s)["Tb"][120], ".2f", "C")
    rep.kv("own estimate from 1.7 bar: outlet", fun(g["H"]), ".4f", "bar")
    # what the 1.7 -> p_in step is (Chapter 20's model, read by name):
    # p_in = p_box + rho (v_box^2 - v^2)/2 - K_c rho v^2/2
    with open(os.path.join(c.ROOT, "companion/ch20/expected/l_pressure.txt"), encoding="utf-8") as fh:
        line = [x for x in fh if x.startswith("v box, v channel")][0]
    vbox, vch = (float(t) for t in line.split()[-2:])
    rho_in = c.props(s["T_in"], "rho")
    drop = (s["p_bar"] - h20["p_in"]) * 1e5
    acc = 0.5 * rho_in * (vch ** 2 - vbox ** 2)
    rep.kv("inlet step 1.7 bar -> channel inlet", drop / 1e3, ".3f", "kPa")
    rep.kv("  v box, v channel (Ch 20)", f"{vbox:.4f}  {vch:.4f}", unit="m/s")
    rep.kv("  reversible acceleration rho(v^2-vb^2)/2", acc / 1e3, ".3f", "kPa")
    rep.kv("  remainder = contraction loss", (drop - acc) / 1e3, ".3f", "kPa")
    rep.kv("  as K_c on rho v^2/2", (drop - acc) / (0.5 * rho_in * vch ** 2), ".3f")
    rep.kv("T_sat, Ch 20 inlet / outlet",
           f"{c.t_sat(h20['p_in']):.2f} / {c.t_sat(h20['p_out']):.2f}", unit="C")
    # Ch 20 profile: net fall (p_in - p_out)/H = friction - gravity gain
    net = (h20["p_in"] - h20["p_out"]) * 1e5 / g["H"]
    fric20 = net + gg
    rep.kv("Ch 20 profile: net fall, friction = net + rho g",
           f"{net / 1e3:.2f}  {fric20 / 1e3:.2f}", unit="kPa/m")
    rep.kv("  flow fraction where friction = rho g, (rho g / friction)^(1/1.75)",
           (gg / fric20) ** (1 / 1.75), ".3f")
    cases = [("constant 1.7 bar", dict(s, p_profile=None)),
             ("Ch 20 profile (base)", s),
             ("own estimate from 1.7 bar", dict(s, p_profile=fun))]
    rows = []
    for name, ss in cases:
        pr = c.hot_channel(ss, n=241)
        jj = min(range(241), key=lambda k: pr["TONB"][k] - pr["Tw"][k])
        rows.append([name, c.onb_margin_K(pr), pr["z"][jj] * 100, c.onb_power_ratio(ss)])
    rep.table(["pressure model", "gap K", "z cm", "ONB ratio"], rows,
              ["", ".2f", ".1f", ".3f"])
    rep.save("companion/ch21/expected/l_pressure.txt")


def ch19_compare():
    """Hot-spot wall temperature of this chapter (engineering factor 1.2,
    local h) against Chapter 19's clean spec hot plate (no engineering
    factor, Chapter 19's constant mean-channel h), both read from their
    programs by name, split into a bulk part and a film part, each at its
    own axial position, and the film part split further."""
    s = c.reference()
    g = s["geom"]
    p = c.hot_channel(s, n=241)
    i = max(range(len(p["z"])), key=lambda k: p["Tw"][k])
    ho = c._handover(19)
    pl = ho["plates"]["spec hot plate"]
    He19, h19 = pl["He_m"], ho["h_W_m2K"]
    z19 = g["H"] / 2 + pl["s_wall_max_m"]
    rise19 = pl["T_out_C"] - ho["T_in_C"]
    fr19 = model.rise_fraction(z19, g["H"], He19)
    Tb19 = ho["T_in_C"] + rise19 * fr19
    q19 = pl["q0_W_m2"] * model.flux_shape(z19, g["H"], He19) / model.flux_shape(g["H"] / 2, g["H"], He19)
    f19 = pl["T_wall_max_C"] - Tb19
    z21, Tb21, Tw21, h21, q21 = p["z"][i], p["Tb"][i], p["Tw"][i], p["h"][i], p["q"][i]
    f21 = Tw21 - Tb21
    fr21 = model.rise_fraction(z21, g["H"], s["He"])
    rise21 = p["dT_rise"]
    rep = Report()
    rep.line("Hot-spot wall: this chapter (x 1.2, local h) vs Ch 19 clean plate")
    rows = [["Ch 21 (F_E 1.2)", z21 * 100, Tb21, q21 / 1e3, h21, f21, Tw21],
            ["Ch 19 (F_E 1)", z19 * 100, Tb19, q19 / 1e3, h19, f19, pl["T_wall_max_C"]]]
    rep.table(["case", "z cm", "T_b C", "q kW/m2", "h", "film K", "T_w C"], rows,
              ["", ".2f", ".2f", ".1f", ".0f", ".2f", ".2f"])
    rep.line("z from the channel inlet; each wall maximum at its own z")
    rep.kv("gap Ch 21 - Ch 19", Tw21 - pl["T_wall_max_C"], ".3f", "K")
    rep.kv("  bulk part T_b21 - T_b19", Tb21 - Tb19, ".3f", "K")
    rep.kv("  film part film21 - film19", f21 - f19, ".3f", "K")
    rep.kv("ratios Ch21/Ch19: rise, peak flux", f"{rise21 / rise19:.4f}  {max(p['q']) / pl['q0_W_m2']:.4f}")
    rep.kv("bulk: factor (rise ratio - 1) at Ch 19 z", rise19 * (rise21 / rise19 - 1) * fr19, "+.3f", "K")
    rep.kv("bulk: position (rise fraction 21 - 19)", rise21 * (fr21 - fr19), "+.3f", "K")
    qr0 = max(p["q"]) / pl["q0_W_m2"]
    pos = (q21 / q19) / qr0
    rep.kv("film: factor (peak flux ratio - 1)", f19 * (qr0 - 1), "+.3f", "K")
    rep.kv("film: position (local flux shape)", f19 * qr0 * (pos - 1), "+.3f", "K")
    rep.kv("film: h (Ch 19 mean / Ch 21 local - 1)", f19 * qr0 * pos * (h19 / h21 - 1), "+.3f", "K")
    rep.kv("  h ratio Ch 19 / Ch 21", h19 / h21, ".4f")
    rep.save("companion/ch21/expected/l_ch19.txt")


def water_trap_state() -> tuple[dict, dict]:
    """Hot channel of OUR core, the one with the water-filled flux trap
    (Chapters 15 and 19), read by name from Chapter 19's hand-over: radial x
    local factor F_film on the heat flux and the film drop, F_rise on the
    water rise (mean of the two plates of the channel), axial cosine with
    H_e = 0.76 m (F_z 1.311). Engineering factor 1.2 applied as ANL did
    (on the hot-channel power, so on flux and rise alike). Never mixed with
    the aluminium-block core (ANL 1.581 / 1.61) or the specification."""
    ho = c._handover(19)
    s = c.reference(F_RL=1.0, He=ho["He_m"])
    fe = R("hrr.hcf_engineering")
    ff, fr = ho["F_RL_film_water_trap"], ho["F_RL_water_rise_water_trap"]
    return s, {"Fq": ff * fe, "Fbulk": fr * fe, "Ffilm": ff * fe, "F_film": ff, "F_rise": fr,
               "F_E": fe, "F_z": ho["F_z_cosine"], "He": ho["He_m"]}


def cores():
    """The two hot channels of the chapter side by side: the benchmark's
    SPECIFICATION factors (1.4 x 1.5 x 1.2, the chapter's published chain)
    and our WATER-TRAP core (Ch 15/19 factors). Writes l_cores.txt and the
    wall curve of the water-trap channel for the profile figure."""
    s_spec = c.reference()
    s_wt, f = water_trap_state()
    fe = f["F_E"]
    rf = R("hrr.hcf_radial_local")
    cases = [("spec", s_spec, (rf * fe, rf * fe, rf * fe), dict(s_spec, F_RL=1.0)),
             ("trap x1.2", s_wt, (f["Fq"], f["Fbulk"], f["Ffilm"]), s_wt),
             ("trap x1.0", s_wt, (f["F_film"], f["F_rise"], f["F_film"]), s_wt)]
    rep = Report()
    rep.line("Two hot channels at 10 MW (Ch 20 velocity and pressure, Dittus-Boelter)")
    rep.kv("water trap: F film / F rise / F_z / H_e", f"{f['F_film']:.2f} / {f['F_rise']:.2f} / "
           f"{f['F_z']:.4f} / {f['He']:.2f} m")
    rows = []
    prof = {}
    for name, _, (Fq, Fb, Ff), base in cases:
        # F_RL = 1 in base: the factors carry the whole radial x local part
        b = dict(base, F_RL=1.0, He=base["He"])
        p = c.factored(b, Fq, Fb, Ff)
        r = c.ratios(b, Fq, Fb, Ff)
        j = max(range(len(p["z"])), key=lambda k: p["Tw"][k])
        prof[name] = p
        rows.append([name, max(p["q"]) / 1e3, p["T_out"], p["Tw"][j], p["z"][j] * 100, r["gap"],
                     r["onb"], r["ofi"], r["chfr_m"], r["chfr_sk"]])
    rep.table(["case", "q max", "T_out", "T_w", "z cm", "gap K", "ONB", "OFI",
               "CHF M", "CHF SK"], rows,
              ["", ".1f", ".2f", ".2f", ".1f", ".2f", ".3f", ".3f", ".2f", ".2f"])
    rep.line("spec: 1.4 x 1.5 x 1.2; trap: Ch 19 water-trap factors, F_E 1.2 or 1")
    rep.line("q max kW/m2; ONB, OFI: power ratios; CHF M, SK: flux ratios (Mirshak, S-K)")
    rep.save("companion/ch21/expected/l_cores.txt")
    pw = prof[cases[1][0]]
    write_csv("diagrams/data/ch21-profile-wt.csv", ["z_cm", "Tb", "Tw", "TONB"],
              [[pw["z"][k] * 100, pw["Tb"][k], pw["Tw"][k], pw["TONB"][k]] for k in range(0, 241, 4)])
    return {name: row for name, row in zip([x[0] for x in cases], rows)}


if __name__ == "__main__":
    profile()
    pressure()
    ch19_compare()
    cores()
