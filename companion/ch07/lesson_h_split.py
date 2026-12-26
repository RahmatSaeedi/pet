"""Lesson h-modified, last part. Two questions about the one-group account:

1. the bare HRR-size cylinder with the zero of the flux on the surface, and
   with the zero one fast-group extrapolation distance outside it;
2. who crosses the surface of the REFLECTED core: net fast and net thermal
   neutrons per 100 neutrons born, from a two-group finite-difference
   cylinder (benchmark cell constants, one axial buckling with 8 cm savings
   for both groups, water all round or 8 cm of graphite and then water).

The second is a one-dimensional picture without the flux trap; its sign and
its rough size are used in the text, not its decimals. The method (two
groups) is the subject of Chapter 10."""
from __future__ import annotations

import math

import numpy as np

from common import data, model
import lib_h
from homayoun.report import Report

GRAPHITE_CM = 8.0                  # one row of reflector elements
CELLS_PER_CM = 10


# [start: solve]
def bare(d_out: float) -> dict:
    """Fresh-fuel cylinder, flux zero d_out cm outside every face."""
    d1, d2, sa1, sa2, nf1, nf2, s12, kinf = data.reg("hrr_xs2g.fuel_leu_bu0")
    c = lib_h.collapse_two_group(d1, d2, sa1, sa2, nf1, nf2, s12)
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10
    b2 = model.buckling("fcyl", r + d_out, h + 2 * d_out)
    return {"b2": b2, "k": lib_h.k_bare(kinf, c["M2"], b2),
            "leak": 1 - model.non_leakage(c["M2"], b2),
            "k2g": lib_h.k_two_group(d1, d2, sa1, sa2, nf1, nf2, s12, b2)}


def reflected(graphite_cm: float) -> dict:
    """Two-group k and the currents through the side of the core, per 100
    neutrons born."""
    f = data.reg("hrr_xs2g.fuel_leu_bu0")
    w = data.reg("hrr_xs2g.water")
    g = list(data.reg("hrr_xs2g.graphite"))
    g[4] = data.reg("ch10.graphite_s12_corrected")
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10
    bz2 = (math.pi / (h + 2 * data.reg("hrr.axial_reflector_savings_cm"))) ** 2
    water_cm = data.reg("hrr.water_reflector_x_mm") / 10
    mats = {"fuel": (f[0], f[1], f[2], f[3], f[4], f[5], f[6]),
            "water": (w[0], w[1], w[2], w[3], 0.0, 0.0, w[4]),
            "graphite": (g[0], g[1], g[2], g[3], 0.0, 0.0, g[4])}
    regions = [("fuel", r)]
    if graphite_cm > 0:
        regions.append(("graphite", graphite_cm))
    regions.append(("water", water_cm))
    reg1, reg2, names = [], [], []
    for name, width in regions:
        d1, d2, a1, a2, _, _, s = mats[name]
        n = round(width * CELLS_PER_CM)
        reg1.append((width, n, {"D": d1, "sa": a1 + s + d1 * bz2}))
        reg2.append((width, n, {"D": d2, "sa": a2 + d2 * bz2}))
        names += [name] * n
    m1, m2 = model.Mesh("cyl", reg1), model.Mesh("cyl", reg2)
    vol = m1.volumes()
    pick = lambda i: np.array([mats[n][i] for n in names])
    nf1, nf2, s12 = pick(4), pick(5), pick(6)
    t1, t2 = model.loss_matrix(m1), model.loss_matrix(m2)
    src, k = np.ones(m1.n), 1.0
    for _ in range(2000):
        p1 = model.thomas(*t1, src * vol / k)
        p2 = model.thomas(*t2, s12 * p1 * vol)
        new = nf1 * p1 + nf2 * p2
        k_new = k * (new * vol).sum() / (src * vol).sum()
        done = abs(k_new - k) < 1e-10
        src, k = new, k_new
        if done:
            break
    born = (src * vol).sum() / k                # neutrons born per cm
    i = names.count("fuel")                     # face i-1 | i is the surface
    area = 2 * math.pi * m1.edges[i]
    out = {"k": k}
    core = np.array([n == "fuel" for n in names])
    for g_, mesh, phi in (("fast", m1, p1), ("thermal", m2, p2)):
        dl, dr, hl, hr = mesh.D[i - 1], mesh.D[i], mesh.h[i - 1], mesh.h[i]
        j = 2 * dl * dr / (dl * hr + dr * hl) * (phi[i - 1] - phi[i])
        phi_s = phi[i - 1] - j * hl / (2 * dl)
        out[g_] = 100 * j * area / born
        out[g_ + " out"] = 100 * (phi_s / 4 + j / 2) * area / born
        d = mats["fuel"][0 if g_ == "fast" else 1]
        out[g_ + " axial"] = 100 * (d * bz2 * phi * vol)[core].sum() / born
    out["side"] = out["fast"] + out["thermal"]
    out["all fast"] = out["fast"] + out["fast axial"]
    out["all thermal"] = out["thermal"] + out["thermal axial"]
    out["all"] = out["all fast"] + out["all thermal"]
    return out
# [end: solve]


def main():
    d1 = data.reg("hrr_xs2g.fuel_leu_bu0")[0]
    d2 = data.reg("hrr_xs2g.fuel_leu_bu0")[1]
    r_c = data.reg("hrr.fuel_trap_radius_cm")
    d_ex = model.extrapolation_distance(d1)
    r = Report()
    r.line("1. Bare cylinder of the HRR core's size, fresh LEU")
    rows = []
    for name, d in (("flux zero on the surface", 0.0),
                    ("flux zero at d_ex, fast group", d_ex)):
        b = bare(d)
        rows.append([name, d, b["b2"], 100 * b["leak"], b["k"], b["k2g"]])
    r.table(["case", "d cm", "B2 1/cm2", "leak %", "k (M2)", "k (2 groups)"],
            rows, ["s", ".2f", ".4e", ".1f", ".4f", ".4f"])
    r.line()
    r.line("Core radius in transport mean free paths 3D of the core mixture")
    r.kv("3 D1, 3 D2", f"{3 * d1:.2f}, {3 * d2:.3f} cm")
    r.kv("R/(3 D1), R/(3 D2)", f"{r_c / (3 * d1):.1f}, {r_c / (3 * d2):.1f}")
    r.line()
    r.line("2. Net leakage of the reflected core per 100 neutrons born")
    rows = []
    for name, t in (("water all round", 0.0),
                    (f"{GRAPHITE_CM:g} cm C + water", GRAPHITE_CM)):
        s = reflected(t)
        rows.append([name, s["k"], s["fast"], s["thermal"], s["fast axial"],
                     s["thermal axial"], s["all fast"], s["all thermal"],
                     s["all"], s["fast out"] + s["thermal out"]])
    r.table(["reflector", "k", "fast", "th", "ax f", "ax th", "all f",
             "all th", "all", "out"], rows,
            ["s", ".4f", "+.1f", "+.1f", "+.1f", "+.1f", "+.1f", "+.1f",
             ".1f", ".1f"])
    r.line("fast, th: net through the side; ax: through top and bottom;")
    r.line("out: outward partial currents through the side, both groups")
    r.save("companion/ch07/expected/lesson_h_split.txt")


if __name__ == "__main__":
    main()
