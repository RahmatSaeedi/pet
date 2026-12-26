"""Data of the Chapter 31 figures (diagrams/data/ch31-*.csv). Every curve uses
the same functions and register values as the lesson it belongs to.

    python companion/ch31/figs.py
"""
from __future__ import annotations

import math
import os

import numpy as np

import common as c
from common import ROOT, data, m
import l_d_doping as d
import l_g_alloc as g
import l_h_extra as h
import puzzle


def csv(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch31-{name}.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(",".join(head) + "\n")
        for r in rows:
            fh.write(",".join(f"{v:.6g}" for v in r) + "\n")


def timeline():
    """Mn-56 activity (saturation = 1) through irradiation, wait and count, min."""
    r = c.reg("naa_relative")
    lam = c.analyte("Mn-56")["lam"]
    ti = r["t_irr_s"]
    rows = []
    for t in np.linspace(0, ti + r["decay_std_s"] + r["t_count_s"], 121):
        a = 1 - math.exp(-lam * t) if t <= ti else (1 - math.exp(-lam * ti)) * math.exp(-lam * (t - ti))
        rows.append([t / 60, a * 100])
    csv("timeline", ["t", "a"], rows)


def k0curve():
    """(f + Q0,Au)/(f + Q0,x) against f."""
    q = {p: m.q0_of(c.analyte(p)["s0"], c.analyte(p)["i0"]) for p in ("Au-198", "Co-60", "Mo-99")}
    csv("k0", ["f", "co", "mo"], [[f, (f + q["Au-198"]) / (f + q["Co-60"]), (f + q["Au-198"]) / (f + q["Mo-99"])]
                                  for f in np.geomspace(3, 300, 61)])


def epi():
    q = {n: m.q0_of(c.xs(n, "sigma_g"), c.xs(n, "I_g")) for n in ("Au-197", "Mn-55", "Mo-98")}
    csv("epi", ["f", "au", "mn", "mo"], [[f] + [100 * h.epi_share(q[n], f) for n in ("Au-197", "Mn-55", "Mo-98")]
                                         for f in np.geomspace(3, 300, 61)])


def self_():
    n_a = data.constant("NA_per_mol")
    n = c.reg("interference")["density_fe"] * n_a / c.aw("Fe") * 1e-24
    sa, ss = n * c.xs_el("Fe", "sigma_a"), n * c.xs_el("Fe", "sigma_s_bound")
    csv("self", ["t", "gabs", "gsc"], [[t * 10, h.slab_g(sa * t), h.slab_g_scat(t, sa, ss)]
                                       for t in np.linspace(0.005, 0.6, 61)])


def ntd():
    s = d.silicon()
    pos = c.position("graphite_row")
    e = 1 + s["q0"] / pos["f"]
    rows = []
    for rho in np.geomspace(10, 1000, 41):
        n = d.needed_n(rho, s["r"]["mobility_cm2_per_Vs"], s["e"])
        rows.append([rho, d.thermal_fluence(n, s["n30"], s["s0"], e)])
    csv("ntd", ["rho", "fl"], rows)


def lag():
    s = d.silicon()
    pos = c.position("graphite_row")
    n = d.needed_n(100.0, s["r"]["mobility_cm2_per_Vs"], s["e"])
    ti = d.thermal_fluence(n, s["n30"], s["s0"], 1 + s["q0"] / pos["f"]) / pos["phi_th"]
    lam = s["lam31"]
    rows = []
    for t in np.concatenate([np.linspace(0, ti / 3600, 13), np.linspace(ti / 3600 + 0.1, 16, 60)]):
        x = t * 3600
        made = min(x / ti, 1.0) * 100
        p = (100 * (x - (1 - math.exp(-lam * x)) / lam) / ti if x <= ti
             else 100 * m.p_fraction_at(lam, ti, x))
        rows.append([t, made, p, made - p])
    csv("lag", ["t", "made", "p", "si"], rows)


def uniform():
    s = d.silicon()
    ldif = d.si_diffusion(s)["l_dif"]
    rows = []
    for x in np.linspace(-1, 1, 81):
        rows.append([x] + [100 * m.bessel_i0(abs(x) * R / ldif) / m.bessel_i0(R / ldif) for R in (5.0, 7.5, 10.0)])
    csv("radial", ["x", "d10", "d15", "d20"], rows)
    he = data.reg("hrr.active_height") / 10 + 2 * data.reg("hrr.axial_reflector_savings_cm")
    csv("axial", ["z", "f"], [[z, 100 * math.cos(math.pi * z / he)] for z in np.linspace(-20, 20, 81)])


def rotate():
    a, b = c.reg("rotation")["tilt_across_position_pct"] / 100, 0.05
    csv("rotate", ["x", "still", "rot"], [[x, 1 + a * x + b * x * x, h.rotated_fluence(abs(x), a, b)]
                                          for x in np.linspace(-1, 1, 81)])


def image():
    """Neutrons per pixel along a line across the water layer, one Poisson sample."""
    r = c.reg("radiography")
    w, al = h.lamarsh_tot("H2O"), h.lamarsh_tot("Al")
    n0 = r["fluence_for_image_n_per_cm2"] * (r["detector_blur_um"] * 1e-4) ** 2
    t, tw = r["sample_al_cm"], r["sample_water_cm"]
    rng = np.random.default_rng(31)
    rows = []
    for i in range(100):
        inside = 35 <= i < 65
        mean = n0 * (math.exp(-al * (t - tw) - w * tw) if inside else math.exp(-al * t))
        rows.append([i * 0.1, mean, rng.poisson(mean)])
    csv("image", ["x", "mean", "n"], rows)


def tradeoff():
    r = c.reg("radiography")
    phi = c.position("graphite_row")["phi_th"]
    b = r["detector_blur_um"] * 1e-3
    rows = []
    for ld in np.geomspace(30, 1000, 41):
        ug = r["gap_cm"] * 10 / ld
        rows.append([ld, ug, math.hypot(ug, b), r["fluence_for_image_n_per_cm2"] / (phi * m.inlet_to_image(ld))])
    csv("tradeoff", ["ld", "ug", "tot", "t"], rows)


def edge():
    csv("edge", ["u", "e"], [[u / 2, 100 * h.esf(u)] for u in np.linspace(-1, 1, 81)])


def xray():
    n_a = data.constant("NA_per_mol")
    lo = data.nuclear()["photon_100keV"]["mu_rho_cm2_g"]
    co = puzzle.coefficients()["neutron"]
    n = {"water": co[1] / data.reg("materials06.water_density_20C"), "Al": co[0] / data.reg("materials06.density_Al")}
    for el in ("Fe", "Cd", "Lu"):
        n[el] = n_a / c.aw(el) * (c.xs_el(el, "sigma_a") + c.xs_el(el, "sigma_s_bound")) * 1e-24
    order = ("water", "Al", "Fe", "Cd", "Lu")
    csv("xray", ["i", "n", "g"], [[i, n[k], lo[k]] for i, k in enumerate(order)])


def bismuth():
    bi = data.nuclear()["beam_materials"]["Bi"]
    rho = bi["density_g_cm3"]["value"]
    nb = rho * data.constant("NA_per_mol") / c.aw("Bi") * 1e-24
    sa, ss = nb * bi["sigma_a_b"]["value"], nb * bi["sigma_s_b"]["value"]
    mu = bi["mu_rho_cm2_g"]["values"][0] * rho
    csv("bi", ["t", "g", "nbest", "nworst"], [[t, math.exp(-mu * t), math.exp(-sa * t), math.exp(-(sa + ss) * t)]
                                              for t in np.linspace(0, 16, 33)])


def price():
    a = c.reg("allocation")
    y, val, cap, p_av, _, _ = g.build(a, d.silicon(), c.position("graphite_row"))
    rows = []
    for p in np.linspace(0, 10, 101):
        rows.append([p, -g.solve_lp(val, cap, float(p)).fun])
    csv("value", ["p", "v"], rows)
    e1, e2, e3 = cap["NAA"], cap["NAA"] + cap["NTD"], cap["NAA"] + cap["NTD"] + cap["beam"]
    csv("price", ["p", "l"], [[0, val["NAA"]], [e1, val["NAA"]], [e1, val["NTD"]], [e2, val["NTD"]],
                              [e2, val["beam"]], [e3, val["beam"]], [e3, 0], [10, 0]])


def tubes():
    """Total value with 0, 1 and 2 tubes against the silicon demand (t per year)."""
    a = c.reg("allocation")
    s, pos = d.silicon(), c.position("graphite_row")
    rows = []
    for dem in np.linspace(100, 180, 81):
        _, val, cap, p_av, _, _ = g.build({**a, "ntd_demand_t_per_year": float(dem)}, s, pos)
        rows.append([dem] + [-g.solve_lp(val, cap, p_av, fixed_beam=nb).fun / 1000 for nb in (0, 1, 2)])
    csv("tubes", ["d", "v0", "v1", "v2"], rows)


def main():
    for fn in (timeline, k0curve, epi, self_, ntd, lag, uniform, rotate, image, tradeoff, edge, xray, bismuth, price, tubes):
        fn()


if __name__ == "__main__":
    main()
