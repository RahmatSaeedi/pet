"""Lessons sec-ch23-e-solid, -e-layers, -e-kappa, -e-numeric: conduction in
the teaching capsules. Solid cylinder (eq-ch23-solid), hollow layers and the
series resistances (eq-ch23-shell), the annular target, kappa(T) by the
Kirchhoff integral and porosity (Maxwell-Eucken), and the radial finite-
volume solver checked against the analytic profile.

    python companion/ch23/l_conduction.py
"""
import contextlib
import io
import math

import numpy as np

from common import Report, model, prop, save, t23, write_csv
import capsule
from l_source import sources


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    base = capsule.chain("TeO2", src=src)
    tt = src["targets"]["TeO2"]
    q1 = base["q1"]
    q3 = base["q3"]
    r = base["r_t"]
    # ---------- e-solid
    rep = Report()
    t_ref = base["t_s"]                       # first estimate: kappa at the target surface (chain)
    k_he = capsule.gas_k("He", t_ref + model.T0_K)
    k_eff = capsule.oxide_kappa("TeO2", t_ref)
    rep.line("Solid cylinder, uniform source (TeO2 capsule, constant kappa)")
    rep.kv("q''' (from l_source)", q3, ".4e", "W/m3")
    rep.kv("R", r * 1000, ".2f", "mm")
    rep.kv("q' = q''' pi R^2", q1, ".1f", "W/m")
    rep.kv("surface temperature T_s (chain, He)", t_ref, ".1f", "C")
    rep.kv("kappa_eff of pressed TeO2 at T_s", k_eff, ".4f", "W/(m K)")
    rep.kv("(He in the pores, kappa_He)", k_he, ".4f", "W/(m K)")
    rep.kv("dT_c = q'''R^2/(4 kappa)", model.solid_cylinder_dt(q3, r, k_eff), ".2f", "K")
    rep.kv("dT_c = q'/(4 pi kappa)", q1 / (4 * math.pi * k_eff), ".2f", "K")
    rep.kv("source shape factor f_c (l_mc_rings)", base["f_c"], ".3f")
    rep.kv("dT_c = f_c q'/(4 pi kappa), first estimate", base["f_c"] * q1 / (4 * math.pi * k_eff), ".2f", "K")
    rep.kv("surface heat flux q''(R) = q'''R/2", q3 * r / 2 / 1e3, ".2f", "kW/m2")
    rep.line()
    rep.line("Same q per gram, other radii (TeO2): dT_c grows as R^2")
    rows = [[rr * 1000, q3 * math.pi * rr ** 2, model.solid_cylinder_dt(q3, rr, k_eff)]
            for rr in (0.003, 0.006, 0.012)]
    rep.table(["R mm", "q' W/m", "dT_c K"], rows, [".1f", ".1f", ".2f"])
    rep.line()
    rows = []
    for n in ("TeO2", "MoO3", "Lu2O3", "Cu"):
        d = src["targets"][n]
        k = capsule.target_kappa(n, t_ref)
        q1n = d["q1"] * 100.0
        rows.append([n, q1n, k, q1n / (4 * math.pi * k)])
    rep.table(["target", "q' W/m", "kappa W/mK", "dT_c K"], rows, ["", ".1f", ".3f", ".3f"])
    save(rep, "l_solid")
    # ---------- e-layers
    rep = Report()
    r_i, r_o = base["r_i"], base["r_o"]
    k_w = base["k_w"]
    hgap = base["gap"]["h"]
    h = base["h"]
    rw = model.shell_resistance(r_i, r_o, k_w)
    rg = 1.0 / (hgap * 2 * math.pi * r)
    rf = model.film_resistance(h, r_o)
    k_s = capsule.oxide_kappa("TeO2", base["t_s"])
    rt = base["f_c"] / (4 * math.pi * k_s)    # first estimate: constant kappa at T_s, real source
    rep.line("Series resistances per metre of the TeO2 capsule (He, 50 um)")
    rep.line("(target: constant kappa at the surface temperature, f_c of l_mc_rings)")
    rep.kv("r_target, r_wall_in, r_wall_out", f"{r*1e3:.3f} {r_i*1e3:.3f} {r_o*1e3:.3f}", "", "mm")
    rows = [["target (f_c/(4 pi kappa))", rt, q1 * rt],
            ["gap 1/(2 pi R h_gap)", rg, q1 * rg],
            ["wall ln(ro/ri)/(2 pi k)", rw, q1 * rw],
            ["film 1/(2 pi ro h)", rf, (q1 + base["q1_w"]) * rf]]
    rep.table(["link", "R' m K/W", "dT K"], rows, ["", ".4e", ".2f"])
    rep.kv("wall own source q1_w", base["q1_w"], ".1f", "W/m")
    rep.kv("wall dT with own source", model.shell_with_source_dt(src["wall"]["q3"] * 1e6, r_i, r_o, k_w, q1), ".4f", "K")
    rep.kv("wall dT without own source", q1 * rw, ".4f", "K")
    t_first = base["t_b"] + q1 * (rt + rg + rw) + (q1 + base["q1_w"]) * rf
    rep.kv("centre, first estimate (sum of the drops + water)", t_first, ".2f", "C")
    rep.kv("target drop with kappa(T) (lesson e-kappa)", base["t_c"] - base["t_s"], ".2f", "K")
    rep.kv("centre with kappa(T)", base["t_c"], ".2f", "C")
    tot = q1 * (rt + rg + rw) + (q1 + base["q1_w"]) * rf
    rep.kv("share of the rise: target, gap", f"{q1 * rt / tot:.3f} {q1 * rg / tot:.3f}")
    save(rep, "l_layers")
    rep = Report()
    rep.line("Annular TeO2 target, same mass and length, cooled outside only")
    a_area = math.pi * r ** 2
    for r1 in (0.0, 0.002, 0.003, 0.004):
        r2 = math.sqrt(r1 ** 2 + a_area / math.pi)
        dt = model.shell_with_source_dt(q3, r1, r2, k_eff) if r1 > 0 else model.solid_cylinder_dt(q3, r2, k_eff)
        rep.kv(f"r1 = {r1*1e3:.1f} mm, r2 = {r2*1e3:.3f} mm", dt, ".2f", "K")
    save(rep, "l_annulus")
    # ---------- e-kappa
    rep = Report()
    tp = t23("targets")
    rep.line("Porous pressed oxide: Maxwell-Eucken kappa_eff / kappa_dense")
    rep.line(f"(columns 3: dense kappa 2.0 W/(m K), helium at T_s {t_ref:.1f} C, {k_he:.4f} W/(m K))")
    rows = []
    for p in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        rows.append([p, model.porosity_maxwell_eucken(1.0, p, 0.0),
                     model.porosity_maxwell_eucken(2.0, p, k_he) / 2.0, 1.0 - p])
    rep.table(["porosity", "empty pores", "He in pores", "1 - P"], rows,
              [".2f", ".4f", ".4f", ".4f"])
    rep.line("Dense 2.0 W/(m K), porosity 0.30, helium in the pores:")
    rep.kv("Maxwell-Eucken (closed pores)", model.porosity_maxwell_eucken(2.0, 0.3, k_he), ".3f", "W/(m K)")
    rep.kv("Landauer (pores that join)", model.porosity_landauer(2.0, 0.3, k_he), ".3f", "W/(m K)")
    k_ar = capsule.gas_k("Ar", t_ref + model.T0_K)
    rep.kv("argon in the pores: Maxwell-Eucken", model.porosity_maxwell_eucken(2.0, 0.3, k_ar), ".3f", "W/(m K)")
    rep.kv("argon in the pores: Landauer", model.porosity_landauer(2.0, 0.3, k_ar), ".3f", "W/(m K)")
    save(rep, "l_porosity")
    write_csv("pores", ["P", "me", "landauer", "line"],
              [[float(p), model.porosity_maxwell_eucken(2.0, float(p), k_he) / 2,
                model.porosity_landauer(2.0, float(p), k_he) / 2, 1 - float(p)]
               for p in np.linspace(0, 0.6, 31)])
    rep = Report()
    t_s = base["t_s"]
    rep.line("kappa(T): Kirchhoff integral against a constant kappa (TeO2)")
    rep.kv("surface temperature T_s (chain)", t_s, ".2f", "C")
    rep.kv("q'/(4 pi)", q1 / (4 * math.pi), ".2f", "W/m")
    k_s = capsule.oxide_kappa("TeO2", t_s)
    rep.kv("kappa at T_s", k_s, ".4f", "W/(m K)")
    rep.kv("source shape factor f_c (l_mc_rings)", base["f_c"], ".3f")
    rep.kv("T_c with kappa(T_s) constant", t_s + base["f_c"] * q1 / (4 * math.pi * k_s), ".2f", "C")
    rep.kv("T_c with kappa(T), Kirchhoff", base["t_c"], ".2f", "C")
    kc = capsule.oxide_kappa("TeO2", base["t_c"])
    rep.kv("kappa at T_c", kc, ".4f", "W/(m K)")
    rep.kv("mean kappa = q'/(4 pi dT)", base["k_t_avg"], ".4f", "W/(m K)")
    # closed form for linear kappa (dense value, no pores): check of eq-ch23-kirchhoff-lin
    k0, beta = 2.0, -1.0e-3
    theta = q1 / (4 * math.pi * k0)
    rep.kv("linear dense kappa: Theta = q'/(4 pi k0)", theta, ".3f", "K")
    rep.kv("T_c - T_s from the inverse transform", model.kirchhoff_linear(theta, k0, beta, 0.0), ".3f", "K")
    save(rep, "l_kappa")
    # ---------- e-numeric
    rep = Report()
    h_out = 1.0 / (2 * math.pi * r * (rg + rw + rf))     # whole outside chain as one h on R
    k_c = 1.2
    t_b = base["t_b"]
    exact_c = t_b + q3 * r / (2 * h_out) + model.solid_cylinder_dt(q3, r, k_c)
    rep.line("Finite volumes, constant kappa 1.2 W/(m K), Robin boundary at R")
    rep.kv("h referred to R (gap+wall+film)", h_out, ".1f", "W/(m2 K)")
    rep.kv("exact centre temperature", exact_c, ".4f", "C")
    rows, errs = [], []
    for n in (4, 8, 16, 32, 64):
        rc, tv, _ = model.radial_fv([model.Layer("t", r, k_c, q3, n)], h_out, t_b)
        t0 = tv[0] + q3 * rc[0] ** 2 / (4 * k_c)
        errs.append(t0 - exact_c)
        rows.append([n, t0, t0 - exact_c])
    rep.table(["cells", "T centre C", "error K"], rows, ["d", ".4f", ".2e"])
    order = math.log(abs(errs[-2] / errs[-1]), 2)
    rep.kv("observed order (last two)", order, ".3f")
    rep.line()
    lay = [model.Layer("TeO2", r, lambda tc: capsule.oxide_kappa("TeO2", tc), q3, 60),
           model.Layer("Al", r_o, k_w, src["wall"]["q3"] * 1e6, 10)]
    # one layer for the wall with the gap as an interface conductance: shift wall start
    lay[1] = model.Layer("Al", r_o - (r_i - r), k_w, src["wall"]["q3"] * 1e6, 10)
    rc, tv, it = model.radial_fv(lay, h, t_b, gaps={0: hgap})
    t0 = tv[0] + q3 * rc[0] ** 2 / (4 * capsule.oxide_kappa("TeO2", tv[0]))
    rep.line("Whole stack, kappa(T), gap as interface (Picard iteration)")
    rep.kv("cells: target, wall", "60, 10")
    rep.kv("Picard tolerance (max change)", "1e-8", "", "K")
    rep.kv("Picard iterations", it, "d")
    rep.kv("T centre, finite volumes", t0, ".2f", "C")
    rep.kv("T centre, chain (Kirchhoff), uniform source", capsule.chain("TeO2", src=capsule.uniform(src))["t_c"],
           ".2f", "C")
    rep.kv("T centre, chain, source of the Monte Carlo", base["t_c"], ".2f", "C")
    save(rep, "l_numeric")
    rr = np.linspace(0.0, r, 41)
    prof = [[float(x * 1e3), base["t_s"] + (base["t_c"] - base["t_s"]) * (1 - (x / r) ** 2)] for x in rr]
    prof += [[r_i * 1e3, base["t_wi"]], [r_o * 1e3, base["t_wo"]], [r_o * 1e3 + 1.5, base["t_b"]]]
    write_csv("profile", ["r_mm", "T"], prof)


if __name__ == "__main__":
    main()
