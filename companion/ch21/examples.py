"""Worked examples of Chapter 21 (outputs we1_superheat.txt ... we8_record.txt;
plot data diagrams/data/ch21-inlet.csv, ch21-flow.csv).
WE 21-1 h and wall superheat; WE 21-2 ONB, OFI and CHF margins; WE 21-3
deterministic vs statistical factors; WE 21-4 inlet temperature; WE 21-5
flow reduction; WE 21-6 channel-gap tolerance; WE 21-7 Monte Carlo of the
hot spot; WE 21-8 hot-channel record. Teaching results - not design values;
no number here is a limit or an acceptance criterion."""
from __future__ import annotations

import math
import random

import common as c
import model
from common import Report, R, write_csv
import lessons_fghi as L


def we1():
    s = c.reference()
    g = s["geom"]
    p = c.hot_channel(s)
    j = max(range(len(p["z"])), key=lambda k: p["Tw"][k])
    Tb, q, z, pz = p["Tb"][j], p["q"][j], p["z"][j], p["p"][j]
    rho, mu, k, cp = (c.props(Tb, x) for x in ("rho", "mu", "k", "cp"))
    v = p["mdot"] / (rho * g["A"])
    re, pr = model.reynolds(rho, v, g["Dh"], mu), model.prandtl(cp, mu, k)
    ts = c.t_sat(pz)
    rep = Report()
    rep.line("WE 21-1: h and wall superheat at the hottest wall point")
    rep.kv("position z from the inlet", z * 100, ".1f", "cm")
    rep.kv("bulk temperature T_b", Tb, ".2f", "C")
    rep.kv("heat flux through the clad", q / 1e3, ".1f", "kW/m2")
    rep.kv("local pressure, T_sat", f"{pz:.4f} bar, {ts:.2f} C")
    rep.kv("rho, mu, k, cp", f"{rho:.2f} {mu:.4e} {k:.4f} {cp:.1f}")
    rep.kv("velocity, Re, Pr", f"{v:.3f}  {re:.0f}  {pr:.3f}")
    rows = []
    for name in ("DB", "ST", "GN"):
        if name == "ST":
            Tw = Tb + q / c.h_coeff("DB", re, pr, k, g["Dh"])
            for _ in range(40):
                h = c.h_coeff("ST", re, pr, k, g["Dh"], mu, c.props(Tw, "mu"))
                Tw = Tb + q / h
        else:
            h = c.h_coeff(name, re, pr, k, g["Dh"])
            Tw = Tb + q / h
        rows.append([name, h, q / h, Tw, Tw - ts])
    rep.table(["corr.", "h W/m2K", "film K", "T_w C", "T_w - T_sat"], rows,
              ["", ".0f", ".2f", ".2f", "+.2f"])
    dT_onb = model.bergles_rohsenow_dT(q, pz)
    rep.kv("superheat needed for ONB here (BR)", dT_onb, ".2f", "K")
    rep.kv("  T_ONB", ts + dT_onb, ".2f", "C")
    rep.kv("spread of T_w (max - min)", max(r_[3] for r_ in rows) - min(r_[3] for r_ in rows), ".2f", "K")
    rep.save("companion/ch21/expected/we1_superheat.txt")


def we2():
    s, r = L.base()
    g = s["geom"]
    rep = Report()
    rep.line("WE 21-2: ONB, OFI and CHF margins of the hot channel (ratios)")
    # ONB: bisection steps printed
    rep.line("ONB power ratio by bisection on the smallest T_ONB - T_w:")
    lo, hi = 1.0, 4.0
    def gap(rr):
        p = c.factored(s, s["F_E"], s["F_E"], s["F_E"], r=rr)
        return min(a - b for a, b in zip(p["TONB"], p["Tw"]))
    rows = []
    for it in range(6):
        mid = 0.5 * (lo + hi)
        gm = gap(mid)
        rows.append([it + 1, lo, hi, mid, gm])
        if gm > 0:
            lo = mid
        else:
            hi = mid
    rep.table(["step", "lo", "hi", "mid", "gap K"], rows, ["d", ".4f", ".4f", ".4f", "+.3f"])
    rep.kv("converged ONB ratio", r["onb"], ".3f")
    rep.kv("OFI: R(eta 32.5, D_he)", r["R_wf"], ".4f")
    rep.kv("OFI ratio R (T_sat,out - T_in)/dT", r["ofi"], ".3f")
    rep.kv("CHF Mirshak / peak q''", f"{r['q_m']/1e6:.3f} / {r['qmax']/1e6:.4f} = {r['chfr_m']:.3f}")
    rep.kv("CHF Sudo-Kaminaga / peak q''", f"{r['q_sk']/1e6:.3f} / {r['qmax']/1e6:.4f} = {r['chfr_sk']:.3f}")
    rep.kv("power at ONB, OFI (MW)", f"{10*r['onb']:.2f}  {10*r['ofi']:.2f}")
    rep.save("companion/ch21/expected/we2_margins.txt")


def we3():
    res = L.combine()
    s, r0 = L.base()
    rep = Report()
    rep.line("WE 21-3: deterministic vs statistical hot-channel factors")
    rep.line("(see l_factors.txt for the PLTEMP check and l_combine.txt for the table)")
    rows = [["spec 1.2", 1.2, 1.2, 1.2, r0["Tw_max"], r0["gap"], r0["onb"]]]
    for m in ("det", "stat", "mixed"):
        fq, fb, ff, rr = res[m]
        rows.append([m, fq, fb, ff, rr["Tw_max"], rr["gap"], rr["onb"]])
    rep.table(["method", "Fq", "Fbulk", "Ffilm", "Tw max", "gap K", "ONB"], rows,
              ["", ".3f", ".3f", ".3f", ".2f", ".2f", ".3f"])
    det, st = res["det"][3], res["stat"][3]
    rep.kv("ONB ratio det / stat", det["onb"] / st["onb"], ".3f")
    rep.save("companion/ch21/expected/we3_combine.txt")


def we4():
    s0 = c.reference()
    rep = Report()
    rep.line("WE 21-4: inlet temperature and the margins (benchmark factors)")
    rows, csv = [], []
    for T in R("ch21.scans")["T_in_C"]:
        s = dict(s0, T_in=float(T))
        r = c.ratios(s, s["F_E"], s["F_E"], s["F_E"])
        rows.append([T, r["T_out"], r["Tw_max"], r["gap"], r["onb"], r["ofi"], r["chfr_m"], r["chfr_sk"]])
        csv.append([T, r["onb"], r["ofi"], r["chfr_m"], r["chfr_sk"]])
    rep.table(["T_in", "T_out", "Tw max", "gap K", "ONB", "OFI", "CHFR M", "CHFR SK"], rows,
              [".0f", ".2f", ".2f", ".2f", ".3f", ".3f", ".2f", ".2f"])
    a, b = rows[0], rows[-1]
    n = b[0] - a[0]
    rep.kv("mean slope of the gap", (b[3] - a[3]) / n, ".3f", "K per K")
    rep.kv("mean slope of the ONB ratio", (b[4] - a[4]) / n, ".4f", "per K")
    rep.kv("mean slope of the OFI ratio", (b[5] - a[5]) / n, ".4f", "per K")
    rep.save("companion/ch21/expected/we4_inlet.txt")
    write_csv("diagrams/data/ch21-inlet.csv", ["T_in", "onb", "ofi", "chfr_m", "chfr_sk"], csv)


def we5():
    s0 = c.reference()
    g = s0["geom"]
    rep = Report()
    rep.line("WE 21-5: steady reduced flow at 10 MW (single phase; laminar floor)")
    rows, csv = [], []
    for fr in R("ch21.scans")["flow_frac"]:
        s = dict(s0, flow_frac=float(fr), h_corr="RULE")
        p = c.hot_channel(s)
        mid = len(p["z"]) // 2
        re = p["Re"][mid]
        # transition rule of lesson c-limits: min(DB, Gn) between 2300 and 1e4
        regime = "turb" if re > 1e4 else ("trans" if re > 2300 else "lam")
        r = c.ratios(s, s["F_E"], s["F_E"], s["F_E"])
        rows.append([fr, s0["v_nom"] * fr, re, regime, r["T_out"], r["Tw_max"], r["gap"], r["ofi"]])
        csv.append([fr, r["Tw_max"], r["gap"], r["ofi"]])
        if abs(float(fr) - 0.4) < 1e-9:
            re_in_04 = p["Re"][0]
    rep.table(["flow", "v m/s", "Re mid", "regime", "T_out", "Tw max", "gap K", "OFI"], rows,
              [".2f", ".3f", ".0f", "", ".2f", ".2f", "+.2f", ".3f"])
    rep.line("h: Dittus-Boelter above Re 1e4, min(DB, Gnielinski) in transition")
    rep.kv("Re at the channel inlet, flow 0.40", re_in_04, ".0f")
    rep.save("companion/ch21/expected/we5_flow.txt")
    write_csv("diagrams/data/ch21-flow.csv", ["flow", "Tw_max", "gap", "ofi"], csv)


def we6():
    s, r0 = L.base()
    a = R("ch21.gap_tolerance")
    h20 = c.ch20()
    rep = Report()
    rep.line("WE 21-6: a channel 0.10 mm narrower than nominal")
    t_n, t_h = a["nominal_mm"], a["nominal_mm"] - a["minus_mm"]
    for alpha in (0.2, 0.25, 1.0):
        gs = model.gap_subfactors(t_n, t_h, alpha) if alpha < 1 else \
            {"v_ratio": (t_h / t_n) ** 2, "F_bulk": (t_n / t_h) ** 3, "F_h": t_h / t_n}   # laminar: Nu fixed, h ~ 1/t, narrow channel has higher h
        rep.kv(f"alpha {alpha}: v ratio, F_bulk, F_h",
               f"{gs['v_ratio']:.4f}  {gs['F_bulk']:.4f}  {gs['F_h']:.4f}")
    Fb = h20["rise_factor_gap"] or model.gap_subfactors(t_n, t_h, 0.2)["F_bulk"]
    vr = h20["velocity_ratio_gap"] or model.gap_subfactors(t_n, t_h, 0.2)["v_ratio"]
    Fh = vr ** -0.8 * (t_h / t_n) ** 0.2
    rep.kv("Ch 20 network: F_bulk, velocity ratio", f"{Fb:.4f}  {vr:.4f}")
    rep.kv("F_h = v_ratio^-0.8 (t_h/t_n)^0.2", Fh, ".4f")
    r = c.ratios(s, s["F_E"], s["F_E"] * Fb, s["F_E"] * Fh)
    rep.kv("hot channel with the narrow gap: T_out", r["T_out"], ".2f", "C")
    rep.kv("  Tw max (nominal gap)", r0["Tw_max"], ".2f", "C")
    rep.kv("  Tw max (narrow gap)", r["Tw_max"], ".2f", "C")
    rep.kv("  ONB ratio nominal / narrow", f"{r0['onb']:.3f} / {r['onb']:.3f}")
    rep.kv("  OFI ratio nominal / narrow", f"{r0['ofi']:.3f} / {r['ofi']:.3f}")
    rep.save("companion/ch21/expected/we6_gap.txt")


def we7():
    s, r0 = L.base()
    gap = L.factors()
    items = L.subfactor_table(R("ch21.hcf_teaching"), gap)
    mc = R("ch21.monte_carlo")
    rnd = random.Random(mc["seed"] + 1)
    k = mc["k_sigma"]
    sysq = model.combine_deterministic([it[2] for it in items if it[0] == "systematic"])
    sysb = model.combine_deterministic([it[3] for it in items if it[0] == "systematic"])
    sysf = model.combine_deterministic([it[4] for it in items if it[0] == "systematic"])
    p = c.factored(s, 1.0, 1.0, 1.0)
    j = max(range(len(p["z"])), key=lambda kk: p["Tw"][kk])
    Tin, Tb0, Tw0 = s["T_in"], p["Tb"][j], p["Tw"][j]
    n = mc["n"]
    tws = []
    for _ in range(n):
        z = [rnd.gauss(0.0, 1.0) for _ in items]
        fb = sysb
        ff = sysf
        for zi, it in zip(z, items):
            if it[0] == "random":
                fb *= 1.0 + (it[3] - 1.0) / k * zi
                ff *= 1.0 + (it[4] - 1.0) / k * zi
        tws.append(Tin + fb * (Tb0 - Tin) + ff * (Tw0 - Tb0))
    tws.sort()
    mean = sum(tws) / n
    sd = math.sqrt(sum((t - mean) ** 2 for t in tws) / (n - 1))
    lvl = 0.5 * (1 + math.erf(k / math.sqrt(2)))
    cb = L.combos(items)
    Tw_mixed = Tin + cb["Fbulk"]["mixed"] * (Tb0 - Tin) + cb["Ffilm"]["mixed"] * (Tw0 - Tb0)
    Tw_det = Tin + cb["Fbulk"]["det"] * (Tb0 - Tin) + cb["Ffilm"]["det"] * (Tw0 - Tb0)
    rep = Report()
    rep.line("WE 21-7: Monte Carlo of the wall temperature at the hottest point")
    rep.kv("samples, tolerance = k sigma", f"{n}, k = {k:.0f}")
    rep.kv("nominal hot plate: T_b, T_w (no F_E)", f"{Tb0:.2f}  {Tw0:.2f}", unit="C")
    rep.kv("MC mean and sd of T_w", f"{mean:.2f}  {sd:.2f}", unit="C")
    rep.kv(f"MC quantile at {lvl:.4f}", tws[int(lvl * n)], ".2f", "C")
    rep.kv("mixed method (product x RSS)", Tw_mixed, ".2f", "C")
    rep.kv("deterministic (all worst)", Tw_det, ".2f", "C")
    rep.kv("fraction of MC above the mixed value", sum(t > Tw_mixed for t in tws) / n, ".4f")
    gq = mean + k * sd
    rep.kv("Gaussian reading mean + k sd", gq, ".2f", "C")
    rep.kv("  mixed - Gaussian", Tw_mixed - gq, "+.2f", "K")
    rep.kv("  MC quantile - Gaussian (skew + noise)", tws[int(lvl * n)] - gq, "+.2f", "K")
    dens = math.exp(-0.5 * k * k) / math.sqrt(2 * math.pi) / sd
    rep.kv("  sampling sd of the MC quantile", math.sqrt(lvl * (1 - lvl) / n) / dens, ".2f", "K")
    # what the mixed formula assumes: per random item i, its 2-sigma move of T_w is
    # d_i = sysb (cb_i - 1) dTb + sysf (cf_i - 1) dTf. Gaussian sum = items independent,
    # bulk and film parts of one item together; mixed = RSS of the bulk parts plus RSS
    # of the film parts, i.e. bulk and film random parts fully correlated.
    dTb, dTf = Tb0 - Tin, Tw0 - Tb0
    base_sys = Tin + sysb * dTb + sysf * dTf
    rb = [sysb * (it[3] - 1.0) * dTb for it in items if it[0] == "random"]
    rf = [sysf * (it[4] - 1.0) * dTf for it in items if it[0] == "random"]
    g_sum = base_sys + math.sqrt(sum((a + b) ** 2 for a, b in zip(rb, rf)))
    full_corr = base_sys + math.sqrt(sum(a * a for a in rb)) + math.sqrt(sum(b * b for b in rf))
    rep.line("what the mixed formula assumes (linear in the factors):")
    rep.kv("  systematic only", base_sys, ".2f", "C")
    rep.kv("  Gaussian sum, items independent", g_sum, ".2f", "C")
    rep.kv("  bulk and film random parts fully correlated", full_corr, ".2f", "C")
    rep.kv("  correlation effect (full corr - Gaussian sum)", full_corr - g_sum, "+.2f", "K")
    rep.kv("  skew + noise (MC quantile - Gaussian sum)", tws[int(lvl * n)] - g_sum, "+.2f", "K")
    rep.kv(f"MC quantile, its sampling sd, n", f"{tws[int(lvl * n)]:.2f} +- "
           f"{math.sqrt(lvl * (1 - lvl) / n) / dens:.2f} C, n = {n}")
    full = c.factored(s, cb["Fq"]["mixed"], cb["Fbulk"]["mixed"], cb["Ffilm"]["mixed"])
    rep.kv("mixed factors in the full model (film h at hot T_b)", max(full["Tw"]), ".2f", "C")
    rep.save("companion/ch21/expected/we7_mc.txt")


def we8():
    s, r0 = L.base()
    h20, h19 = c.ch20(), c.ch19()
    rep = Report()
    rep.line("WE 21-8: hot-channel record - which value, which source, which owner")
    rows = [["power", "10 MW", "TECDOC-643 G-0", "benchmark"],
            ["inlet T, flow", "38 C, 1000 m3/h", "TECDOC-643 G-0", "benchmark"],
            ["radial x local", "1.4", "TECDOC-643 G-0", "Ch 15"],
            ["axial", "1.5", "TECDOC-643 G-0", "Ch 15/19"],
            ["engineering", "1.2", "TECDOC-643 G-0", "Ch 21"],
            ["channel velocity", f"{h20['v']:.3f} m/s", h20["source"].split(" (")[0], "Ch 20"],
            ["pressure in/out", f"{h20['p_in']:.3f}/{h20['p_out']:.3f}", h20["source"].split(" (")[0], "Ch 20"],
            ["fuel share", f"{h19['fuel_fraction']:.3f}", h19["source"].split(" (")[0], "Ch 19"],
            ["h correlation", "Dittus-Boelter", "Ch 21 model choice", "Ch 21"],
            ["ONB", "Bergles-Rohsenow", "PLTEMP App. IV", "Ch 21"],
            ["OFI", "W-F eta 32.5", "PLTEMP App. VII", "Ch 21"],
            ["CHF", "Mirshak; S-K", "PLTEMP App. IV", "Ch 21"]]
    rep.table(["quantity", "value", "source", "owner"], rows, ["", "", "", ""])
    rep.save("companion/ch21/expected/we8_record.txt")


if __name__ == "__main__":
    we1()
    we2()
    we3()
    we4()
    we5()
    we6()
    we7()
    we8()
