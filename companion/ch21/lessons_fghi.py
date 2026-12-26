"""Lessons 21-f ... 21-i: flow instability (l_ledinegg.txt, l_whittle.txt),
critical heat flux (l_chfphys.txt, l_mirshak.txt, l_sudo.txt, l_margins.txt),
hot-channel factors (l_factors.txt, l_combine.txt) and sensitivity
(l_sens.txt). Plot data diagrams/data/ch21-{ledinegg,chf,combine,inlet}.csv.
Teaching results - not design values; no number here is a limit."""
from __future__ import annotations

import math
import random

import common as c
import model
from common import Report, R, write_csv


def base():
    s = c.reference()
    return s, c.ratios(s, s["F_E"], s["F_E"], s["F_E"])


# ------------------------------------------------------------------ f

def ledinegg():
    s = c.reference()
    g = s["geom"]
    sat = c.sat()
    A_heat = g["n_plates"] * 2 * g["meat_width"] * g["H"]
    q_hot_mean = s["fuel_fraction"] * s["P"] / A_heat * s["F_RL"] * s["F_E"]
    G0 = c.props(s["T_in"], "rho") * s["v_nom"]
    ts = c.t_sat(c.ch20()["p_out"])
    cp = c.props(s["T_in"] + 10, "cp")
    rep = Report()
    rep.line("Demand curve dp(G) of a uniformly heated channel (HEM teaching model)")
    rep.kv("hot-channel mean heat flux at 10 MW", q_hot_mean / 1e3, ".1f", "kW/m2")
    rep.kv("nominal hot-channel mass flux G0", G0, ".0f", "kg/(m2 s)")
    rep.kv("T_sat at the channel outlet (Ch 20)", ts, ".2f", "C")
    rows, csv = [], []
    for mult in (1.0, 2.5, 4.0):
        q = q_hot_mean * mult
        best = None
        for i in range(400):
            G = G0 * (0.02 + i * 0.98 / 399)
            d = model.demand_curve_hem(G, q, g["H"], g["Dh"], g["Dhe"], s["T_in"], ts, cp,
                                       sat["h_fg"], sat["rho_l"], sat["rho_v"], c.props(60, "mu"))
            csv.append([mult, G / G0, d["dp"] / 1e3])
            if d["x_out"] > 0 and (best is None or d["dp"] < best[1]):
                pass
        # minimum of the curve (search on the falling-rising part)
        Gs = [G0 * (0.02 + i * 0.98 / 399) for i in range(400)]
        dps = [model.demand_curve_hem(G, q, g["H"], g["Dh"], g["Dhe"], s["T_in"], ts, cp,
                                      sat["h_fg"], sat["rho_l"], sat["rho_v"],
                                      c.props(60, "mu"))["dp"] for G in Gs]
        imax = max(range(len(Gs)), key=lambda k: dps[k] if Gs[k] < 0.5 * Gs[-1] else -1)
        imin = min(range(imax, len(Gs)), key=lambda k: dps[k])
        Gmin = Gs[imin]
        dT = 4 * q * g["H"] / (Gmin * cp * g["Dhe"])
        Rmin = dT / (ts - s["T_in"])
        G_sat = 4 * q * g["H"] / (cp * g["Dhe"] * (ts - s["T_in"]))
        rows.append([mult, q / 1e3, Gmin / G0, Rmin, G_sat / G0])
    rep.table(["x mean", "q kW/m2", "G_min/G0", "R at min", "G_sat/G0"], rows,
              [".1f", ".1f", ".4f", ".3f", ".4f"])
    rep.line("G_sat = mass flux at which the outlet just reaches saturation")
    rep.line()
    rep.line("the curve at the 10 MW hot-channel flux (x mean 1.0):")
    tab = []
    for fr in (1.0, 0.5, 0.3, 0.21, 0.18, 0.15, 0.12):
        d = model.demand_curve_hem(G0 * fr, q_hot_mean, g["H"], g["Dh"], g["Dhe"], s["T_in"],
                                   ts, cp, sat["h_fg"], sat["rho_l"], sat["rho_v"],
                                   c.props(60, "mu"))
        tab.append([fr, d["x_out"], d["dp_f"] / 1e3, d["dp_a"] / 1e3, d["dp"] / 1e3])
    rep.table(["G/G0", "x_out", "dp_f kPa", "dp_a kPa", "dp kPa"], tab,
              [".2f", ".5f", ".3f", ".3f", ".3f"])
    rep.kv("rho_l / rho_v at saturation", sat["rho_l"] / sat["rho_v"], ".1f")
    # operating points of a flat supply line at the nominal pressure drop
    def dmd(fr):
        return model.demand_curve_hem(G0 * fr, q_hot_mean, g["H"], g["Dh"], g["Dhe"], s["T_in"],
                                      ts, cp, sat["h_fg"], sat["rho_l"], sat["rho_v"],
                                      c.props(60, "mu"))["dp"]
    dp0 = dmd(1.0)
    grid = [0.005 + i * 0.995 / 2000 for i in range(2001)]
    roots = []
    for a_, b_ in zip(grid[:-1], grid[1:]):
        if (dmd(a_) - dp0) * (dmd(b_) - dp0) < 0:
            roots.append(model.bisect(lambda x: dmd(x) - dp0, a_, b_, tol=1e-7))
    ipk = max(range(400), key=lambda k: dmd(0.005 + k * 0.2 / 400))
    rep.kv("flat supply at dp(G0)", dp0 / 1e3, ".3f", "kPa")
    rep.kv("  crossings G/G0", "  ".join(f"{x:.4f}" for x in roots + [1.0]))
    rep.kv("  peak of the demand curve", f"{dmd(0.005 + ipk * 0.2 / 400) / 1e3:.2f} kPa at "
           f"G/G0 {0.005 + ipk * 0.2 / 400:.3f}")
    rise = 4 * q_hot_mean * g["H"] / (G0 * cp * g["Dhe"])
    rep.kv("HEM rise at G0 (wall flux only, c_p at T_in+10)", rise, ".3f", "K")
    rep.save("companion/ch21/expected/l_ledinegg.txt")
    wide = {}
    for mult, gg, dp in csv:
        wide.setdefault(round(gg, 6), {})[mult] = dp
    write_csv("diagrams/data/ch21-ledinegg.csv", ["G_over_G0", "dp1", "dp25", "dp4"],
              [[gg, v[1.0], v[2.5], v[4.0]] for gg, v in sorted(wide.items())])


def whittle():
    s, r = base()
    g = s["geom"]
    rep = Report()
    rep.line("Whittle-Forgan onset of flow instability, HRR hot channel")
    rep.kv("heated diameter D_he", g["Dhe"] * 1e3, ".3f", "mm")
    rep.kv("heated length L_h", g["H"] * 1e3, ".0f", "mm")
    rep.kv("L_h / D_he", g["H"] / g["Dhe"], ".1f")
    wf = R("ch21_corr.whittle_forgan")
    rows = []
    for eta in (wf["eta_mean"], wf["eta"]):
        for name, d in (("D_he", g["Dhe"]), ("D_h", g["Dh"])):
            Rr = model.whittle_forgan_R(d, g["H"], eta)
            rows.append([eta, name, Rr])
    rep.table(["eta", "diam.", "R"], rows, [".2f", "", ".4f"])
    rep.kv("hot-channel rise at 10 MW", r["T_out"] - s["T_in"], ".3f", "K")
    ts = c.t_sat(c.ch20()["p_out"])
    rep.kv("T_sat at outlet - T_in", ts - s["T_in"], ".3f", "K")
    for eta in (wf["eta_mean"], wf["eta"]):
        Rr = model.whittle_forgan_R(g["Dhe"], g["H"], eta)
        ofi = model.ofi_power_ratio(r["T_out"] - s["T_in"], s["T_in"], ts, Rr)
        rep.kv(f"OFI power ratio, eta {eta:.2f}", ofi, ".3f")
        rep.kv(f"  flow fraction at OFI (1/ratio)", 1 / ofi, ".4f")
        rep.kv(f"  velocity at OFI", s["v_nom"] / ofi, ".3f", "m/s")
    x = wf["eta"] * g["Dhe"] / g["H"]
    Rb = model.whittle_forgan_R(g["Dhe"], g["H"], wf["eta"])
    rep.kv("eta D_he / L_h (eta 32.5), 1 - R", f"{x:.4f}  {1 - Rb:.4f}")
    rep.kv("  dR/R per d(eta)/eta = -(1-R)", -(1 - Rb), ".4f")
    # Peclet number G D_he c_p / k (Saha-Zuber: St = 0.0065 holds for Pe > 7e4)
    Tm = 0.5 * (s["T_in"] + r["T_out"])
    G = c.props(s["T_in"], "rho") * s["v_nom"]
    pe = G * g["Dhe"] * c.props(Tm, "cp") / c.props(Tm, "k")
    ofi_e = model.ofi_power_ratio(r["T_out"] - s["T_in"], s["T_in"], ts,
                                  model.whittle_forgan_R(g["Dhe"], g["H"], wf["eta"]))
    pe_h = pe * g["Dh"] / g["Dhe"]
    rep.kv("Peclet G D c_p / k, D_he / D_h", f"{pe:.0f} / {pe_h:.0f}")
    rep.kv("  at the OFI flow (eta 32.5)", f"{pe / ofi_e:.0f} / {pe_h / ofi_e:.0f}")
    # Bowring / INTERATOM parameter along the channel
    p = c.factored(s, s["F_E"], s["F_E"], s["F_E"])
    v = p["v"] * 100
    etas = [model.bowring_eta(v, p["Tsat"][k] - p["Tb"][k], p["q"][k] / 1e4)
            for k in range(len(p["z"])) if p["q"][k] > 1e5]
    rep.kv("Bowring eta = V dT_sub / q'' (min)", min(etas), ".0f", "cm3 K/(W s)")
    rep.kv("  ANL published (its own factors)", R("ch21_corr.anl_margins_leu")["eta_min_cm3K_Ws"], ".0f")
    rep.save("companion/ch21/expected/l_whittle.txt")


# ------------------------------------------------------------------ g

def chfphys():
    sat = c.sat()
    rep = Report()
    rep.line("Pool-boiling CHF of water at 1.7 bar (Kutateladze-Zuber form)")
    grp = sat["h_fg"] * math.sqrt(sat["rho_v"]) * (sat["sigma"] * model.G_ACC
                                                    * (sat["rho_l"] - sat["rho_v"])) ** 0.25
    rep.kv("h_fg rho_v^1/2 [sigma g drho]^1/4", grp / 1e6, ".3f", "MW/m2")
    rep.kv("q_CHF with K = 0.131 (~pi/24)", model.chf_zuber(sat["h_fg"], sat["rho_l"], sat["rho_v"],
                                                         sat["sigma"]) / 1e6, ".3f", "MW/m2")
    rep.kv("q_CHF with K = 0.149 (large flat plate)", model.chf_zuber(sat["h_fg"], sat["rho_l"],
           sat["rho_v"], sat["sigma"], K=0.149) / 1e6, ".3f", "MW/m2")
    lam = model.laplace_length(sat["sigma"], sat["rho_l"], sat["rho_v"])
    rep.kv("Laplace length sqrt(sigma/(g drho))", lam * 1e3, ".3f", "mm")
    rep.kv("Taylor wavelength 2 pi sqrt(3) x Laplace", 2 * math.pi * math.sqrt(3) * lam * 1e3, ".2f", "mm")
    q = 577.8e3
    rep.line("wall temperature jump at the hot-spot flux if h fell to h_x:")
    rows = [[hx, q / hx] for hx in (17580, 5000, 1000, 300)]
    rep.table(["h_x W/m2K", "film drop K"], rows, [".0f", ".0f"])
    rep.save("companion/ch21/expected/l_chfphys.txt")


def mirshak():
    s, r = base()
    rep = Report()
    rep.line("Mirshak CHF for the HRR hot channel (heated-exit subcooling)")
    h20 = c.ch20()
    v, dT, p = s["v_nom"], r["dT_sub_out"], h20["p_out"]
    f1, f2, f3 = 1 + 0.1198 * v, 1 + 0.00914 * dT, 1 + 0.19 * p
    rep.kv("velocity U", v, ".3f", "m/s")
    rep.kv("exit subcooling T_sat - T_out", dT, ".2f", "K")
    rep.kv("exit pressure", p, ".4f", "bar")
    rep.kv("factors (1+0.1198U), (1+0.00914dT)", f"{f1:.4f}  {f2:.4f}")
    rep.kv("factor (1+0.19P)", f3, ".4f")
    rep.kv("q_CHF = 1.51 x product", r["q_m"] / 1e6, ".3f", "MW/m2")
    rep.kv("peak heat flux of the hot channel", r["qmax"] / 1e6, ".4f", "MW/m2")
    rep.kv("CHF ratio (Mirshak)", r["chfr_m"], ".3f")
    rng = R("ch21_corr.mirshak_range")
    rep.kv("data range U, P", f"{rng['v_m_s'][0]}-{rng['v_m_s'][1]} m/s, "
                              f"{rng['p_bar'][0]}-{rng['p_bar'][1]} bar")
    rep.save("companion/ch21/expected/l_mirshak.txt")


def sudo():
    s, r = base()
    g = s["geom"]
    sat = c.sat()
    sk = r["sk"]
    rep = Report()
    rep.line("Sudo-Kaminaga CHF scheme for the HRR hot channel (downward flow)")
    lam = model.laplace_length(sat["sigma"], sat["rho_l"], sat["rho_v"])
    rep.kv("Laplace length lambda", lam * 1e3, ".4f", "mm")
    rep.kv("scale sqrt(lambda rho_v g drho)", sk["scale"], ".4f", "kg/(m2 s)")
    rep.kv("mass flux G", c.props(s["T_in"], "rho") * s["v_nom"], ".0f", "kg/(m2 s)")
    rep.kv("G*", sk["Gstar"], ".1f")
    rep.kv("A / A_h", g["A"] / (g["Ph"] * g["H"]), ".5f")
    rep.kv("W / lambda", g["width"] / lam, ".2f")
    rep.kv("dT*_in, dT*_out", f"{sk['dTin']:.4f}  {sk['dTout']:.4f}")
    rep.kv("q*_1 (high flow)", sk["q1"], ".4f")
    rep.kv("q*_2 (bulk saturation)", sk["q2"], ".4f")
    rep.kv("q*_3 (flooding, low flow)", sk["q3"], ".5f")
    rep.kv("G*_1 (boundary of region III)", sk["G1"], ".0f")
    rep.kv("region", sk["region"])
    rep.kv("q*_CHF", sk["qstar"], ".4f")
    rep.kv("q_CHF = q* h_fg scale", sk["q_chf"] / 1e6, ".3f", "MW/m2")
    rep.kv("CHF ratio (Sudo-Kaminaga, vs peak)", r["chfr_sk"], ".3f")
    avg = r["qmax"] / s["F_z"]
    rep.kv("  vs hot-channel mean flux", sk["q_chf"] / avg, ".3f")
    rep.kv("  peak / mean flux of the hot channel (F_z)", s["F_z"], ".4f")
    # c_p in dT*_in: the program uses saturated liquid at 1.7 bar; PLTEMP writes the
    # inlet enthalpy subcooling dh_in, i.e. the mean c_p between T_in and T_sat
    ts_out = c.t_sat(c.ch20()["p_out"])
    nn = 200
    cp_mean = sum(c.props(s["T_in"] + (i + 0.5) * (ts_out - s["T_in"]) / nn, "cp")
                  for i in range(nn)) / nn
    rep.kv("c_p used: saturated liquid at 1.7 bar", f"{sat['cp_l']:.1f} at {sat['T']:.2f} C",
           unit="J/(kg K)")
    rep.kv("  mean c_p from T_in to T_sat(outlet)", cp_mean, ".1f", "J/(kg K)")
    rep.kv("  q_CHF with that mean c_p", sk["q_chf"] * cp_mean / sat["cp_l"] / 1e6, ".3f", "MW/m2")
    # flow fraction at which the S-K CHF falls to the peak flux (power fixed)
    def f_sk(fr):
        rr = c.ratios(dict(s, flow_frac=fr), s["F_E"], s["F_E"], s["F_E"])
        return rr["q_sk"] - rr["qmax"]
    fr_sk = model.bisect(f_sk, 0.15, 1.0, tol=1e-6)
    rep.kv("flow fraction where S-K CHF = peak flux (10 MW)", fr_sk, ".4f")
    rep.save("companion/ch21/expected/l_sudo.txt")
    # CHF vs velocity (plot), same inlet temperature and power
    rows = []
    for i in range(30):
        frac = 0.15 + i * 0.85 / 29 * 1.2
        ss = dict(s, flow_frac=frac)
        rr = c.ratios(ss, s["F_E"], s["F_E"], s["F_E"])
        rows.append([s["v_nom"] * frac, rr["q_m"] / 1e6, rr["q_sk"] / 1e6, rr["qmax"] / 1e6])
    write_csv("diagrams/data/ch21-chf.csv", ["v", "mirshak", "sudo", "qmax"], rows)


def margins():
    s, r = base()
    anl = R("ch21_corr.anl_margins_leu")
    rep = Report()
    rep.line("Margins of the HRR hot channel at 10 MW as ratios (teaching values)")
    rep.kv("ONB power ratio (Bergles-Rohsenow)", r["onb"], ".3f")
    rep.kv("OFI power ratio (Whittle-Forgan, eta 32.5)", r["ofi"], ".3f")
    rep.kv("CHF ratio, Mirshak", r["chfr_m"], ".3f")
    rep.kv("CHF ratio, Sudo-Kaminaga", r["chfr_sk"], ".3f")
    rep.kv("smallest T_ONB - T_w", r["gap"], ".2f", "K")
    E = s["F_E"]
    pr = c.chf_power_ratios(s, E, E, E)
    rep.line("power ratio to CHF (flow and inlet temperature fixed):")
    rep.kv("  Sudo-Kaminaga (q*_2 branch)", pr["q_sk"], ".3f")
    rep.kv("  outlet reaches saturation at", pr["r_sat"], ".3f")
    dm = c.chf_at(s, E, E, E, pr["r_sat"])
    rep.kv("  Mirshak CHF ratio at that power", dm["q_m"] / dm["qmax"], ".3f")
    rep.kv("  Mirshak power ratio", ">= " + f"{pr['r_sat']:.3f}"
           + " (capped)" if pr["q_m"] is None else f"{pr['q_m']:.3f}")
    rep.kv("  1 / (outlet-saturation power ratio) = flow fraction", 1 / pr["r_sat"], ".4f")
    rep.line("order of the thresholds as power rises (power ratios):")
    rep.line(f"  ONB {r['onb']:.3f} < S-K, peak-flux convention {pr['q_sk']:.3f}"
             f" < OFI {r['ofi']:.3f}")
    rep.line(f"  < outlet saturation (S-K branch 2 on its own footing; Mirshak cap)"
             f" {pr['r_sat']:.3f}")
    rep.line()
    rep.line("ANL published steady state, its equilibrium LEU core (comparison):")
    rep.kv("  radial x local, axial", f"{anl['radial_local']}  {anl['axial']}")
    rep.kv("  total engineering factor", anl["engineering"], ".2f")
    rep.kv("  ONB margin, DNB margin (Mirshak)", f"{anl['onb_margin']}  {anl['dnb_margin_mirshak']}")
    # this model with ANL's factors: engineering 1.58 on flux, bulk and film
    ss = dict(s, F_RL=anl["radial_local"])
    E = anl["engineering"]
    ra = c.ratios(ss, E, E, E)
    rep.kv("this model, ANL factors: ONB ratio", ra["onb"], ".3f")
    rep.kv("this model, ANL factors: CHF Mirshak", ra["chfr_m"], ".3f")
    rep.line("where the 1.58 goes and which velocity (ONB ratio, CHF Mirshak):")
    v551 = c.v551()
    alt = []
    for name, ss2, fb in (("flux, bulk, film; Ch 20 v", ss, E),
                          ("flux and film only; Ch 20 v", ss, 1.0),
                          ("flux, bulk, film; 551-ch. v", dict(ss, v_nom=v551), E),
                          ("flux and film only; 551-ch. v", dict(ss, v_nom=v551), 1.0)):
        rr = c.ratios(ss2, E, fb, E)
        alt.append([name, ss2["v_nom"], rr["onb"], rr["chfr_m"]])
    rep.table(["factor placement; velocity", "v m/s", "ONB", "CHFR M"], alt,
              ["", ".3f", ".3f", ".3f"])
    # local CHF ratio along the channel (Mirshak with exit subcooling, fixed)
    p = c.factored(s, s["F_E"], s["F_E"], s["F_E"])
    rows = []
    for k in range(20, 241, 40):
        rows.append([p["z"][k] * 100, p["q"][k] / 1e3, r["q_m"] / p["q"][k],
                     r["q_sk"] / p["q"][k]])
    rep.table(["z cm", "q kW/m2", "CHFR M", "CHFR SK"], rows, [".1f", ".1f", ".2f", ".2f"])
    rep.save("companion/ch21/expected/l_margins.txt")
    write_csv("diagrams/data/ch21-margins.csv", ["z_cm", "gap_K", "chfr_m"],
              [[p["z"][k] * 100, p["TONB"][k] - p["Tw"][k], r["q_m"] / max(p["q"][k], 1.0)]
               for k in range(0, 241, 4)])


# ------------------------------------------------------------------ h

def subfactor_table(tab: dict, gap: dict | None = None):
    """Per-item Fq, Fbulk, Ffilm (= Fq x Fh) from a register table."""
    items = []
    for kind in ("random", "systematic"):
        for name, f in tab[kind].items():
            fq = f.get("Fq", 1.0)
            fb = f.get("Fbulk", 1.0)
            ff = f.get("Ffilm", fq * f.get("Fh", 1.0))
            items.append((kind, name, fq, fb, ff))
    if gap is not None:
        items.append(("random", "channel_gap", 1.0, gap["F_bulk"], gap["F_h"]))
    return items


def combos(items):
    out = {}
    for col, idx in (("Fq", 2), ("Fbulk", 3), ("Ffilm", 4)):
        ran = [it[idx] for it in items if it[0] == "random"]
        sysf = [it[idx] for it in items if it[0] == "systematic"]
        out[col] = {"det": model.combine_deterministic(ran + sysf),
                    "stat": model.combine_statistical(ran + sysf),
                    "rand": model.combine_statistical(ran),
                    "sys": model.combine_deterministic(sysf),
                    "mixed": model.combine_mixed(sysf, ran)}
    return out


def factors():
    s, r = base()
    rep = Report()
    rep.line("Check: PLTEMP guide Table V-1 recombined (published example)")
    t = R("ch21_corr.pltemp_table_v1")
    cb = combos(subfactor_table(t))
    rep.table(["", "Fq", "Fbulk", "Ffilm"],
              [["random (RSS)", cb["Fq"]["rand"], cb["Fbulk"]["rand"], cb["Ffilm"]["rand"]],
               ["  printed", t["printed_random"]["Fq"], t["printed_random"]["Fbulk"], t["printed_random"]["Ffilm"]],
               ["systematic (product)", cb["Fq"]["sys"], cb["Fbulk"]["sys"], cb["Ffilm"]["sys"]],
               ["  printed", t["printed_systematic"]["Fq"], t["printed_systematic"]["Fbulk"], t["printed_systematic"]["Ffilm"]],
               ["mixed", cb["Fq"]["mixed"], cb["Fbulk"]["mixed"], cb["Ffilm"]["mixed"]],
               ["  printed", t["printed_product"]["Fq"], t["printed_product"]["Fbulk"], t["printed_product"]["Ffilm"]]],
              ["", ".3f", ".3f", ".3f"])
    rep.line()
    a = R("ch21.gap_tolerance")
    gs = model.gap_subfactors(a["nominal_mm"], a["nominal_mm"] - a["minus_mm"], a["friction_alpha"])
    h20 = c.ch20()
    rep.line(f"gap {a['nominal_mm']} - {a['minus_mm']} mm, turbulent formulas (alpha {a['friction_alpha']}):")
    rep.kv("  velocity ratio", gs["v_ratio"], ".4f")
    rep.kv("  F_bulk = (t_n/t_h)^(3/(2-a))", gs["F_bulk"], ".4f")
    rep.kv("  F_h = (t_n/t_h)^((0.4+a)/(2-a))", gs["F_h"], ".4f")
    if h20["rise_factor_gap"]:
        rep.kv("  Ch 20 network: velocity ratio", h20["velocity_ratio_gap"], ".4f")
        rep.kv("  Ch 20 network: coolant rise factor", h20["rise_factor_gap"], ".4f")
        fh20 = h20["velocity_ratio_gap"] ** -0.8 * ((a["nominal_mm"] - a["minus_mm"]) / a["nominal_mm"]) ** 0.2
        rep.kv("  F_h from the Ch 20 velocity ratio", fh20, ".4f")
        gap = {"F_bulk": h20["rise_factor_gap"], "F_h": fh20}
    else:
        gap = gs
    rep.save("companion/ch21/expected/l_factors.txt")
    return gap


def combine():
    s, r0 = base()
    gap = factors()
    items = subfactor_table(R("ch21.hcf_teaching"), gap)
    cb = combos(items)
    rep = Report()
    rep.line("Teaching subfactors for the HRR hot channel (A-401) and combinations")
    rep.table(["item", "type", "Fq", "Fbulk", "Ffilm"],
              [[it[1][:20], it[0][:4], it[2], it[3], it[4]] for it in items],
              ["", "", ".3f", ".3f", ".3f"])
    rows = []
    res = {}
    for meth in ("det", "stat", "mixed"):
        fq, fb, ff = cb["Fq"][meth], cb["Fbulk"][meth], cb["Ffilm"][meth]
        rr = c.ratios(s, fq, fb, ff)
        res[meth] = (fq, fb, ff, rr)
        rows.append([meth, fq, fb, ff, rr["Tw_max"], rr["onb"], rr["ofi"], rr["chfr_m"]])
    rr = r0
    rows.insert(0, ["spec 1.2", 1.2, 1.2, 1.2, rr["Tw_max"], rr["onb"], rr["ofi"], rr["chfr_m"]])
    rep.line()
    rep.table(["method", "Fq", "Fbulk", "Ffilm", "Tw max", "ONB", "OFI", "CHFR M"], rows,
              ["", ".3f", ".3f", ".3f", ".2f", ".3f", ".3f", ".2f"])
    # Monte Carlo of the random items (each tolerance = k sigma), systematic at full value
    mc = R("ch21.monte_carlo")
    rnd = random.Random(mc["seed"])
    k = mc["k_sigma"]
    sys_ = {col: model.combine_deterministic([it[idx] for it in items if it[0] == "systematic"])
            for col, idx in (("Fq", 2), ("Fbulk", 3), ("Ffilm", 4))}
    samples = {"Fq": [], "Fbulk": [], "Ffilm": []}
    for _ in range(mc["n"]):
        for col, idx in (("Fq", 2), ("Fbulk", 3), ("Ffilm", 4)):
            pass
        z = [rnd.gauss(0.0, 1.0) for _ in items]
        for col, idx in (("Fq", 2), ("Fbulk", 3), ("Ffilm", 4)):
            f = 1.0
            for zi, it in zip(z, items):
                if it[0] == "random":
                    f *= 1.0 + (it[idx] - 1.0) / k * zi
            samples[col].append(f)
    rep.line()
    rep.line(f"Monte Carlo: {mc['n']} samples, each random tolerance = {k:.0f} sigma")
    p_level = 0.5 * (1 + math.erf(k / math.sqrt(2)))
    rep.kv("one-sided level of k sigma", p_level, ".4f")
    for col in ("Fq", "Fbulk", "Ffilm"):
        xs = sorted(samples[col])
        q = xs[int(p_level * len(xs))]
        rep.kv(f"{col}: MC quantile / RSS", f"{q:.4f} / {cb[col]['rand']:.4f}")
    # our core (water-filled trap): the same mixed subfactors on the Ch 15/19 factors
    import lessons_d as LD
    s_wt, f = LD.water_trap_state()
    b = dict(s_wt, F_RL=1.0)
    rows_wt = []
    for meth in ("spec 1.2", "mixed"):
        if meth == "mixed":
            fq, fb, ff = cb["Fq"]["mixed"], cb["Fbulk"]["mixed"], cb["Ffilm"]["mixed"]
        else:
            fq = fb = ff = f["F_E"]
        rw = c.ratios(b, f["F_film"] * fq, f["F_rise"] * fb, f["F_film"] * ff)
        rows_wt.append(["trap " + meth, fq, fb, ff, rw["Tw_max"], rw["onb"], rw["ofi"], rw["chfr_m"]])
    rep.line()
    rep.line("our core (water-filled trap; F film 2.10, F rise 1.9, He 0.76 m),")
    rep.line("same engineering factors:")
    rep.table(["method", "Fq", "Fbulk", "Ffilm", "Tw max", "ONB", "OFI", "CHFR M"], rows_wt,
              ["", ".3f", ".3f", ".3f", ".2f", ".3f", ".3f", ".2f"])
    rep.save("companion/ch21/expected/l_combine.txt")
    write_csv("diagrams/data/ch21-combine.csv", ["method", "Fq", "Fbulk", "Ffilm"],
              [[m, res[m][0], res[m][1], res[m][2]] for m in ("det", "stat", "mixed")])
    return res


# ------------------------------------------------------------------ i

def sens():
    s, r0 = base()
    rep = Report()
    rep.line("Sensitivity of the margins (benchmark factors, central differences)")
    cases = [("T_in (+1 K)", "T_in", 1.0, False), ("flow (+1 %)", "flow_frac", 0.01, True),
             ("power (+1 %)", "power_frac", 0.01, True)]
    rows = []
    for name, key, step, rel in cases:
        hi = dict(s, **{key: s[key] + step})
        lo = dict(s, **{key: s[key] - step})
        rh = c.ratios(hi, s["F_E"], s["F_E"], s["F_E"])
        rl = c.ratios(lo, s["F_E"], s["F_E"], s["F_E"])
        rows.append([name, (rh["Tw_max"] - rl["Tw_max"]) / 2, (rh["gap"] - rl["gap"]) / 2,
                     (rh["onb"] - rl["onb"]) / 2, (rh["ofi"] - rl["ofi"]) / 2,
                     (rh["chfr_m"] - rl["chfr_m"]) / 2])
    # pressure: shift the whole profile
    h20 = c.ch20()
    g = s["geom"]
    pr = []
    for d in (+0.05, -0.05):
        ss = dict(s, p_profile=c.p_linear(h20["p_in"] + d, h20["p_mid"] + d, g["H"] / 2))
        pr.append(c.ratios(ss, s["F_E"], s["F_E"], s["F_E"]))
    rows.append(["pressure (+0.05 bar)", (pr[0]["Tw_max"] - pr[1]["Tw_max"]) / 2,
                 (pr[0]["gap"] - pr[1]["gap"]) / 2, (pr[0]["onb"] - pr[1]["onb"]) / 2,
                 (pr[0]["ofi"] - pr[1]["ofi"]) / 2, (pr[0]["chfr_m"] - pr[1]["chfr_m"]) / 2])
    rep.table(["change", "dTw K", "dgap K", "dONB", "dOFI", "dCHFR"], rows,
              ["", "+.3f", "+.3f", "+.4f", "+.4f", "+.4f"])
    rep.save("companion/ch21/expected/l_sens.txt")


if __name__ == "__main__":
    ledinegg()
    whittle()
    chfphys()
    mirshak()
    sudo()
    margins()
    combine()
    sens()
