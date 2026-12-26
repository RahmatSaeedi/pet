"""Worked examples WE 26-1 ... 26-6 (one output file each, expected/weN.txt).

WE 26-1 (A) self-shielding of a gold foil and wire (thermal and resonance)
WE 26-2 (A) production loss in an enriched lutetium pellet
WE 26-3 (N) mutual flux depression of several targets in the trap
WE 26-4 (A) pneumatic short irradiation and decay in transit
WE 26-5 (E) isotope capacity per cycle against the clinical demand (and the (c) test)
WE 26-6 (G) hand-over record of the position inventory
"""
from __future__ import annotations

import math

import numpy as np

import l_capacity
import l_depression as dep
import l_resonance as res
import l_thermal
from common import F_TRAP, Report, data, lu_pellet_xs, model, return_number, save, sigma, t26, BARN


def we1() -> None:
    bd = l_thermal.bodies()
    rep = Report()
    cache: dict = {}
    rep.line("WE 26-1: gold foil (25, 100 um) and wire (R 0.25 mm), trap position")
    rows = []
    for nm in ("Au foil 25 um", "Au foil 100 um", "Au wire R 0.25 mm"):
        v = bd[nm]
        x = v["sa"] * v["l"]
        g_th = model.g_thermal_maxwell(v["shape"], v["size"], v["sa"], v["ss"], 311.15)
        q = res.body_rates(v, "trap", cache)
        g_ep = q["ep_shd"] / q["ep_thin"]
        share = q["ep_thin"] / (q["th_thin"] + q["ep_thin"])
        g_tot = (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
        rows.append([nm, x, 1 / (1 + x), g_th, g_ep, share, g_tot])
    rep.table(["body", "x", "1/(1+x)", "G_th", "G_epi", "epi share", "G_total"], rows,
              ["", ".4f", ".4f", ".4f", ".4f", ".3f", ".4f"])
    rep.line(f"G_th: Maxwell 38 C; G_epi: lump integral 0.5 eV - 10 keV; trap f = {F_TRAP:g}")
    rep.line("x = Sigma_a l (2200 m/s); G_total = shielded/thin of thermal + epithermal")
    # the wire of the example: F_inc on the thermal part only (eq-ch26-total)
    q2 = res.body_rates(v, "trap", cache, return_number(v["size"]))
    f_inc = q2["th_shd"] / q["th_shd"]
    tot = (q2["th_shd"] + q2["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
    import l_positions
    phi = next(p["phi_th"] for p in l_positions.positions() if p["name"] == "flux trap, average")
    thin = q["th_thin"] + q["ep_thin"]          # captures per atom per second in a very thin target
    given = 1.46e-8                             # stated in the example
    rep.line()
    rep.kv("wire: F_inc of the thermal part", f_inc, ".4f")
    rep.kv("wire: R/R0 with F_inc on the thermal part only", tot, ".4f")
    rep.kv("flux from the stated rate 1.46e-8, whole chain", phi * given / thin / tot, ".3e", "1/cm2/s")
    rep.kv("  no correction at all", phi * given / thin, ".3e", "1/cm2/s")
    rep.kv("  only the thermal self-shielding factor", phi * given / thin / (q["th_shd"] / q["th_thin"]), ".3e", "1/cm2/s")
    save(rep, "we1")


def we2() -> None:
    rep = Report()
    rep.line("WE 26-2: Lu2O3 pellet R 0.4 mm, relative density 0.6, trap spectrum")
    rows = []
    cache2: dict = {}
    for th in (0.02586, 0.2, 0.4, 0.6, 0.8, 0.99):
        lx = lu_pellet_xs(th)        # every absorber: Lu-176, Lu-175 and O
        sa, ss = lx["sa"], lx["ss"]
        r = 0.04
        pc = model.p_collide("cyl", r, sa + ss)
        pa = model.p_absorb(pc, sa / (sa + ss), (sa + ss) * 2 * r)
        q = res.body_rates(dict(nuc="Lu-176", shape="cyl", size=r, n=lx["n176"], bg_a0=lx["bg_a0"], bg_s=lx["bg_s"]),
                          "trap", cache2)
        g = (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
        q2 = res.body_rates(dict(nuc="Lu-176", shape="cyl", size=r, n=lx["n176"], bg_a0=lx["bg_a0"], bg_s=lx["bg_s"]),
                            "trap", cache2, return_number(r))
        s = (q2["th_shd"] + q2["ep_shd"]) / (q2["th_thin"] + q2["ep_thin"])
        finc = s / g
        rows.append([th, sa * 2 * r, g, finc, s, 100 * (1 - s), 0.0])
    for r_ in rows:
        r_[6] = r_[0] * r_[4] / (0.02586 * rows[0][4])
    rep.table(["theta176", "x", "G", "F_inc", "S", "loss %", "gain vs nat"], rows,
              ["", ".4f", ".4f", ".4f", ".4f", ".1f", ".2f"])
    rep.line("S = G F_inc, G = energy-dependent lump (thermal + resonance); 1/(1 + P r)")
    rep.line("with r = 0.186 inside the energy average")
    rep.line("loss = 1 - S; gain = theta S/(0.02586 S_nat): production per unit Lu mass")
    rep.line("relative to the natural pellet (first row)")
    s_nat = rows[0][4]
    rep.line()
    rep.kv("S of the natural pellet", s_nat, ".4f")
    rep.kv("true gain at 0.60 vs natural", rows[3][0] * rows[3][4] / (0.02586 * s_nat), ".2f", "x")
    rep.kv("gain if shielding were ignored", 0.60 / 0.02586, ".2f", "x")
    rep.kv("overstatement of the gain by ignoring S (true-gain base)", 100 * ((0.60 / 0.02586) / (rows[3][0] * rows[3][4] / (0.02586 * s_nat)) - 1), ".1f", "%")
    save(rep, "we2")


def we3() -> None:
    rep = Report()
    s_src = dep.trap_calibration()
    f0 = dep.trap_field(s_src)
    rep.line("WE 26-3: black Lu targets in the trap (lattice cell 7.7 x 8.1 cm)")
    rep.line("FD model h = 0.05 cm, source fitted to the Ch 10 trap average")
    lays = dep.layouts()
    rows = []
    for rad in (0.3, 0.6):
        sa, pa, _ = dep.p_of_lu(rad)
        base = base_got = None
        for n in (1, 4, 9):
            q = dep.trap_layout(s_src, f0, rad, sa, pa, lays[n])
            rate = float(np.mean(q["rate"]))
            got = float(np.sum(np.asarray(q["rate"]) * np.asarray(q["local"])))      # captures, place factor included
            base, base_got = base or rate, base_got or got
            rows.append([rad, n, pa, rate / base, got / base_got, min(q["rate"]) / base, max(q["rate"]) / base,
                         q["mean_ratio"]])
    rep.table(["R cm", "N", "P", "per rod", "total", "min", "max", "trap mean"], rows,
              [".1f", ".0f", ".3f", ".4f", ".3f", ".4f", ".4f", ".4f"])
    rep.line("per rod: captures per atom over the single central rod (each over the empty")
    rep.line("flux at its own place); total = captures of all rods, each with the flux of")
    rep.line("its place, over the central rod; trap mean: water left in the trap")
    save(rep, "we3")


def we4() -> None:
    p = t26("pneumatic")
    rep = Report()
    rep.line("WE 26-4: 1 ug of manganese, pneumatic shot, Mn-56 (T 2.5789 h)")
    nmn = 1e-6 / 54.938043 * 6.02214076e23
    lam = math.log(2) / (2.5789 * 3600)
    r = l_pneumatic_rate()
    rep.kv("Mn-55 atoms in 1 ug", nmn, ".4e")
    rep.kv("capture rate per atom (phi_th 1e13, f 150)", r, ".4e", "1/s")
    rep.kv("production rate", nmn * r, ".4e", "1/s")
    rows = []
    for ti in p["t_irr_s"]:
        d = model.delivered_fraction(lam, p["t_in_s"], ti, p["t_out_s"], p["ramp_fraction"])
        a_sat = nmn * r
        rows.append([ti, d, a_sat * d, a_sat * d / 1e3])
    rep.table(["t_irr s", "fraction", "A_deliv Bq", "kBq"], rows, [".0f", ".4e", ".4e", ".3f"])
    rep.kv("transit loss factor e^-lam t_out", math.exp(-lam * p["t_out_s"]), ".5f")
    save(rep, "we4")


def l_pneumatic_rate() -> float:
    p = t26("pneumatic")
    s0, i0 = sigma("Mn-55", "sigma_g"), sigma("Mn-55", "I_g")
    return (s0 + i0 / p["f"]) * p["phi_th"] * BARN


def we5() -> None:
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        res_, tg, occ = l_capacity.main()
    rep = Report()
    rep.line("WE 26-5: clinical demand (Ch 5 basis) on the trap; (c) = illustrative")
    rep.line("weekly input of the Chapter 25 scheduling exercise, a sensitivity test only")
    rows = []
    sums = {"Ch 5": [0.0, 0.0], "(c)": [0.0, 0.0]}
    iso_of = {"Lu": "Lu-177", "I-131": "I-131", "Cu-64": "Cu-64"}
    for k, (d, cap, frac, nb) in occ.items():
        grp = "(c)" if "week" in k else "Ch 5"
        key = {"Lu": "Lu", "I-131": "Te", "Cu-64": "Cu"}[k.split(" ")[0]]
        avail = 12 * res_[key]["nb"]
        rows.append([k + (" (c)" if grp == "(c)" else ""), d, cap, 100 * frac, nb, avail])
        sums[grp][0] += frac
        sums[grp][1] += nb
    rep.table(["demand", "GBq/cyc", "capacity", "% trap", "need", "avail"], rows,
              ["", ".4g", ".4g", ".3f", ".1f", ".0f"])
    rep.line("need = demand / yield per capsule (capsule-batches); avail = 12 sites x n_b")
    rep.kv("sum of the three Ch 5 shares", 100 * sums["Ch 5"][0], ".2f", "% of the whole-trap capacity")
    rep.kv("sum of the three (c) shares", 100 * sums["(c)"][0], ".2f", "% of the whole-trap capacity")
    rep.line("shares add because one capsule slot serves one isotope per batch")
    te = res_["Te"]
    rep.line()
    rep.line("One lateral site (3 axial slots) given to I-131 for a whole cycle")
    dose = float(t26("capacity")["i131_dose_GBq"])
    for turn in (1, 3):
        nb = int(l_capacity.C14_FPD // (te["cs"]["tirr"] + turn))
        got = 3 * nb * te["per"]
        rep.line(f"turnaround {turn} d: {nb} batches, {got:.0f} GBq at delivery, "
                 f"{0.80 * got / dose:.0f} doses of {dose:g} GBq")
    # check by the other grouping: annual route for the Lu clinical case
    ann = l_capacity.LU_DOSES_A * l_capacity.LU_DOSE_GBQ
    cap_year = res_["Lu"]["cap"] * l_capacity.CYCLES_A * 0.80
    rep.kv("check: Lu annual dose activity / (capacity x cycles x 0.80)", 100 * ann / cap_year, ".3f", "%")
    save(rep, "we5")


def we6() -> None:
    rep = Report()
    rep.line("WE 26-6: position hand-over record (read by Chapters 27, 31, DS-IV)")
    import l_positions
    rows = []
    for p in l_positions.positions():
        rows.append([p["name"], p["n"], "-" if p["phi_th"] is None else f"{p['phi_th']:.3e}",
                     "-" if p["f"] is None else f"{p['f']:.1f}"])
    rep.table(["position", "n", "phi_th", "f"], rows, ["", "", "", ""])
    rep.line("phi_th = n_th v0 (D-904); '-' = no value published")
    save(rep, "we6")


def main() -> None:
    import sys
    pick = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    for k in pick:
        globals()["we" + k]()


if __name__ == "__main__":
    main()
