"""Worked examples 15-1 ... 15-8 (one output file per example).

we1_scurve.txt   WE 15-1 (A)   sin^2 bank curves, critical position
we2_budget.txt   WE 15-2 (G/A) budget table and its sensitivity
we3_target.txt   WE 15-3 (A)   target in the trap: peaking and rod worth
we4_peaking.txt  WE 15-4 (A)   benchmark peaking factors and heat flux
we5_cores.txt    WE 15-5 (E)   compact vs benchmark vs larger core
we6_states.txt   WE 15-6 (N)   rod worth and one-rod-out state across core states
we7_loading.txt  WE 15-7 (N)   low-burnup fuel next to the trap: flux vs peaking
we8_record.txt   WE 15-8 (G)   evidence for the core-option record
"""
from __future__ import annotations

import os

import numpy as np

from common import R, BETA, model, cores, Report, write_csv, read_kv, ROOT, ch14
import studies
from lessons_b import consumers, budget

FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")


def we1():
    H, delta = cores.c11.axial()
    t = R("hrr_control15.rod_positions_leu")
    W = t["rel_out_pct"][0] / 100
    r = Report()
    r.kv("bank worth W (ANL 3D, LEU BOL)", W, ".4f")
    r.kv("in dollars", W / BETA, ".2f", "$")
    ht = H + 2 * delta
    norm = model.sin2_fraction(delta + H, ht) - model.sin2_fraction(delta, ht)
    rows = []
    for za in range(0, 61, 5):
        f = model.active_fraction(za, H, delta)
        d = W * model.sin2_differential(delta + za, ht) / norm
        rows.append([za, 100 * (1 - za / H), f, W * f / BETA, d * 1e5, d / BETA * 100])
    r.table(["inserted cm", "withdrawn %", "fraction", "worth $", "pcm/cm", "cents/cm"],
            rows, [".0f", ".1f", ".4f", ".2f", ".1f", ".2f"])
    # [start: solve]
    rho_out = t["rho_pct"][-1] / 100
    z = model.depth_for_fraction(rho_out / W, H, delta)
    d = W * model.sin2_differential(delta + z, ht) / norm
    r.kv("critical insertion (sin^2)", z, ".2f", "cm")
    r.kv("differential worth there", d * 1e5, ".1f", "pcm/cm")
    r.line()
    r.line("sensitivity: bank worth +-5 % (teaching), same excess")
    for f in (0.95, 1.05):
        zz = model.depth_for_fraction(rho_out / (W * f), H, delta)
        r.kv(f"W x {f:.2f}: critical insertion", zz, ".2f", "cm")
    # [end: solve]
    r.line("sensitivity: excess at EOL (BOL - ANL 5 % step)")
    ex_eol = rho_out - model.drho(R("hrr_anl.keff_leu_eol"), R("hrr_anl.keff_leu_bol"))
    r.kv("excess, rods out, EOL estimate", ex_eol, ".4f")
    r.kv("critical insertion at EOL (sin^2)", model.depth_for_fraction(ex_eol / W, H, delta),
         ".2f", "cm")
    r.save("companion/ch15/expected/we1_scurve.txt")


def we2():
    c = consumers()
    rows, left, days, rho_bol, cold_clean, exper, w4, k_in = budget(c)
    r = Report()
    r.kv("left for burnup (budget table)", left, ".5f")
    r.kv("burnup loss rate", c["rate"] * 1e5, ".1f", "pcm/d")
    r.kv("full-power days", days, ".1f", "d")
    r.line()
    r.line("sensitivity of the days to each input (one at a time)")
    xe_phi = R("ch14.xe_mc")["phi_rel_unc"]
    x14 = ch14()
    phi, yx, phix = x14["phi"], x14["xe_sat"], x14["phix"]
    srows = []
    for f in (1 - xe_phi, 1 + xe_phi):
        xe = c["xe_w"] * model.xenon_equilibrium(yx, phi * f, phix)
        d = (left + c["xe"] - xe) / c["rate"]
        srows.append([f"xenon flux x {f:.2f}", -xe * 1e5, d])
    for f in (0.9, 1.1):
        d = left / (c["rate"] * f)
        srows.append([f"loss rate x {f:.2f}", c["rate"] * f * 1e5, d])
    srows.append(["no heating 20 -> 38 C", 0.0, (left - c["temp"]) / c["rate"]])
    r.table(["change", "pcm of item", "days"], srows, ["s", ".0f", ".1f"])
    r.line()
    r.kv("xenon after shutdown", "not in the table (see Ch 14)")
    r.kv("rods (ANL) / cold-clean excess", -w4 / cold_clean, ".2f")
    r.save("companion/ch15/expected/we2_budget.txt")


def we3():
    cm = cores.benchmark_map()
    ctrl = cores.control_positions(cm)
    s0 = cores.solve(cm)
    te_s2 = float(open(os.path.join(ROOT, "companion/ch11/expected/we3_targets.txt"),
                       encoding="utf-8").read().split("\nTe ")[1].split()[1])
    trap_vol = 7.7 * 8.1 * R("hrr.active_height") / 10
    load_te = te_s2 / trap_vol
    r = Report()
    r.kv("Te target strength N sigma (Ch 11)", te_s2, ".4f", "cm2")
    r.kv("trap position volume", trap_vol, ".0f", "cm3")
    r.kv("Te target smeared over the trap", load_te, ".3e", "1/cm")
    rows = []
    e0 = cores.element_table(s0)
    w0 = cores.worth(cm, ctrl)
    for lab, L in (("none", 0.0), ("Te 20 g", load_te), ("heavy 0.02", 0.02)):
        s = cores.solve(cm, frozenset(), L)
        e = cores.element_table(s)
        rc, em = max(e.items(), key=lambda kv: kv[1]["rl"])
        w = cores.worth(cm, ctrl, L)
        rows.append([lab, model.drho(s0["k"], s["k"]) * 1e5, cores.trap_flux(s) / cores.trap_flux(s0),
                     w, (w - w0) / w0 * 100, em["rl"], e[(3, 2)]["rl"], e[(2, 1)]["rl"]])
    r.table(["case", "drho pcm", "trap rel", "W4", "dW4 %", "max RxL", "r4c3", "r3c2"],
            rows, ["s", ".1f", ".4f", ".5f", "+.2f", ".3f", ".3f", ".3f"])
    seff = 0.0498                       # Ch 10 one-parameter trap balance (lesson h-load)
    r.kv("Ch 10 estimate 1/(1+0.02/0.0498)", 1 / (1 + 0.02 / seff), ".3f")
    r.save("companion/ch15/expected/we3_target.txt")


def we4():
    from lessons_fghi import heat
    p, plates, w, h, q = heat()
    sep = R("hrr_control15.peaking_leu_separate")
    fz = R("hrr_control15.axial_peak_cosine")
    fz50 = fz * R("hrr_control15.axial_peak_rods50_factor")
    fe = R("hrr.hcf_engineering")
    hfilm = read_kv("companion/ch13/expected/thermal_params.txt", "film coefficient h")
    r = Report()
    r.kv("mean heat flux", q, ".2f", "W/cm2")
    r.kv("axial: cosine, rods 50 % out", f"{fz:.2f}, {fz50:.3f}")
    rows = []
    for case in ("None", "CFE-1", "SFE-1", "SFE-3"):
        rad, loc, rl, k = sep[case]
        case = "no swap" if case == "None" else case
        for lab, ax in (("rods out", fz), ("rods 50 %", fz50)):
            f = model.hot_spot_factor(rl, ax, fe)
            rows.append([case, lab, rl, f, q * f, q * f * 1e4 / hfilm])
    r.table(["element", "rods", "R x L", "product", "q W/cm2", "film K"], rows,
            ["s", "s", ".3f", ".3f", ".1f", ".1f"])
    spec = model.hot_spot_factor(R("hrr.hcf_radial_local"), R("hrr.hcf_axial"), fe)
    r.kv("benchmark specification product", spec, ".3f")
    r.kv("its hot-spot heat flux", q * spec, ".1f", "W/cm2")
    r.save("companion/ch15/expected/we4_peaking.txt")


def we5():
    opts = R("ch15.core_options")
    cands = {"compact": tuple(opts["compact"]), "benchmark": cores.benchmark_map(),
             "larger": tuple(opts["larger"])}
    ev = {k: studies.evaluate(c) for k, c in cands.items()}
    b = ev["benchmark"]
    r = Report()
    r.line("each quantity relative to the benchmark core (= 1)")
    rows = []
    for k, e in ev.items():
        rows.append([k, e["npos"], e["trap"] / b["trap"], e["core"] / b["core"],
                     e["rl"] / b["rl"], e["u235"] / b["u235"], e["w4"] / b["w4"]])
    r.table(["core", "N", "trap/MW", "core/MW", "RxL", "U-235", "W4"], rows,
            ["s", "d", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line()
    r.line("dominance on (trap flux up, RxL down, days up)")
    names = list(ev)
    for i in names:
        dom = [j for j in names if j != i
               and ev[j]["trap"] >= ev[i]["trap"] and ev[j]["rl"] <= ev[i]["rl"]
               and ev[j]["days"] >= ev[i]["days"]
               and (ev[j]["trap"] > ev[i]["trap"] or ev[j]["rl"] < ev[i]["rl"]
                    or ev[j]["days"] > ev[i]["days"])]
        r.kv(f"{i} dominated by", ", ".join(dom) if dom else "none")
    r.line()
    r.line("sensitivity: model bias +-0.005 on every corrected excess")
    for db in (-0.005, 0.005):
        r.kv(f"days with bias {db:+.3f}",
             ", ".join(f"{k} {(e['rho_c'] - db - e['reserve']) / e['rate']:.1f}"
                       for k, e in ev.items()))
    r.save("companion/ch15/expected/we5_cores.txt")


def we6():
    cm = cores.benchmark_map()
    ctrl = cores.control_positions(cm)
    xe = ch14()["xe_core"]
    b = studies.bias()
    step = R("hrr_cycle14.burnup_step_pct")
    states = [("BOL", cm, 0.0, 0.0), ("EOL (+5 %)", cm, step, 0.0),
              ("BOL, trap load 0.02", cm, 0.0, 0.02),
              ("BOL, fresh SFE-3", studies.substitute(cm, (2, 3), "0"), 0.0, 0.0)]
    r = Report()
    rows = []
    for lab, c, sh, L in states:
        k0 = cores.solve(c, frozenset(), L, None, False, sh)["k"]
        k4 = cores.solve(c, frozenset(ctrl), L, None, False, sh)["k"]
        w3 = max(model.drho(k0, cores.solve(c, frozenset(x for x in ctrl if x != rc), L,
                                            None, False, sh)["k"]) for rc in ctrl)
        rc_ = model.rho(k0) - b
        rows.append([lab, rc_, model.drho(k0, k4), w3, rc_ + xe + w3])
    r.table(["state", "rho corr", "W4", "W3 worst", "cold, Xe 0, 1 out"], rows,
            ["s", "+.4f", ".4f", ".4f", "+.4f"])
    r.line("corrected with the BOL bias; teaching results, no criterion")
    r.save("companion/ch15/expected/we6_states.txt")


def we7():
    cm = cores.benchmark_map()
    # the four whole elements above and below the trap, and four 5 % elements
    # at the corners; taken in pairs opposite each other through the centre
    adj = [(2, 3), (4, 2), (2, 2), (4, 3)]
    fresh = [(1, 4), (5, 1), (1, 1), (5, 4)]
    r = Report()
    rows = []
    out = []
    for nmove in range(0, 5):
        c = cm
        for a, f in list(zip(adj, fresh))[:nmove]:
            c = studies.substitute(c, a, "5")
            c = studies.substitute(c, f, "45")
        s = cores.solve(c)
        e = cores.element_table(s)
        rc, em = max(e.items(), key=lambda kv: kv[1]["rl"])
        ctrl = cores.control_positions(c)
        w4 = cores.worth(c, ctrl)
        rows.append([nmove, s["k"], cores.trap_flux(s), em["rl"],
                     f"r{rc[0] + 1}c{rc[1] + 1}", w4])
        out.append([nmove, cores.trap_flux(s) / 1e14, em["rl"]])
    r.line("n = low-burnup (5 %) elements moved next to the trap, swapped")
    r.line("with 45 % elements from the edge (same element set)")
    r.table(["n", "k", "trap flux", "max RxL", "at", "W4"], rows,
            ["d", ".5f", ".4e", ".3f", "s", ".4f"])
    r.save("companion/ch15/expected/we7_loading.txt")
    write_csv("diagrams/data/ch15-we7.csv", ["n", "trap", "rl"], out)


def we8():
    tg = R("ch15.design_targets")
    r = Report()
    r.kv("teaching target: trap flux per MW", f">= {tg['trap_flux_per_MW_min_rel']:.2f} x model")
    r.kv("teaching target: R x L", f"<= {tg['peaking_rl_max']:.2f}")
    r.kv("teaching target: full-power days", f">= {tg['cycle_days_min']:.0f}")
    final = ("G G G G G", "G 5 5 5 G", "5 C 25 C 5", "25 45 T 45 25", "5 C 25 C 5",
             "G 5 5 5 G", "G G G G G")
    e = studies.evaluate(final)
    b = studies.evaluate(cores.benchmark_map())
    r.line()
    r.line("evidence for option 3 (lesson i-loop) beside the benchmark")
    rows = [["trap flux per MW", b["trap"], e["trap"]],
            ["core flux per MW", b["core"], e["core"]],
            ["max R x L", b["rl"], e["rl"]],
            ["full-power days", b["days"], e["days"]],
            ["four-rod worth", b["w4"], e["w4"]],
            ["cold, Xe 0, 1 rod out", b["sd_out"], e["sd_out"]],
            ["U-235 in core, g", b["u235"], e["u235"]],
            ["mean burnup at BOL, %", studies.mean_burnup(cores.benchmark_map()),
             studies.mean_burnup(final)]]
    r.table(["quantity", "benchmark", "option 3"], rows, ["s", ".4g", ".4g"])
    r.save("companion/ch15/expected/we8_record.txt")


def main():
    for f in (we1, we2, we3, we4, we5, we6, we7, we8):
        f()


if __name__ == "__main__":
    main()
