"""Chapter 19, group e: the plate edge (fin and 2-D field), the finite-volume
solution and its verification, and transient conduction.

Outputs: expected/l_edge.txt, l_fv.txt, l_transient.txt; plot data
diagrams/data/ch19-edge.csv, ch19-transient.csv.
"""
from __future__ import annotations

import math

import numpy as np

from c19 import R, Report, write_csv, model, plate, ch13, read_kv
from lessons_cd import base


def edge():
    p, q3, prod, h, Tb = base()
    g = R("ch19.edge_geometry")
    b = g["margin_mm"] * 1e-3
    t = 2 * (p.a + p.c)
    m = model.fin_m(h, p.kc, t)
    r = Report()
    r.kv("plate thickness t = 2(a + c)", t * 1e3, ".2f", "mm")
    r.kv("unfueled margin b", b * 1e3, ".2f", "mm")
    r.kv("fin parameter m = sqrt(2h/(k t))", m, ".1f", "1/m")
    r.kv("decay length 1/m", 1 / m * 1e3, ".3f", "mm")
    r.kv("m b", m * b, ".4f")
    r.kv("tanh(m b)", math.tanh(m * b), ".4f")
    one = model.composite(q3, p.a, p.c, p.km, p.kc, h, Tb)
    theta0 = one["T"]["film_in"] - Tb          # wall excess over water, 1-D
    qfin = model.fin_heat_per_length(h, p.kc, t, b, theta0)
    r.kv("margin heat per m of height (fin)", qfin, ".1f", "W/m")
    r.kv("meat heat per m of height", q3 * 2 * p.a * p.w, ".0f", "W/m")
    xc, yc, T, dxs, dys = model.fv_2d(q3, p.a, p.c, p.km, p.kc, h, Tb, p.w / 2, b,
                                      g["nx_meat"], g["nx_clad"], g["ny"])
    r.kv("2-D: T at the plate centre", T[0, 0], ".3f", "C")
    r.kv("1-D: meat centre", one["T"]["centre"], ".3f", "C")
    j_edge = int(np.searchsorted(yc, p.w / 2)) - 1
    r.kv("2-D: meat centre at the meat edge", T[0, j_edge], ".3f", "C")
    r.kv("2-D: wall at the plate centre line",
         Tb + (T[-1, 0] - Tb) / (1 + h * dxs[-1] / (2 * p.kc)), ".3f", "C")
    # surface heat flux along y
    Gw = 1.0 / (dxs[-1] / (2 * p.kc) + 1.0 / h)
    qsurf = Gw * (T[-1, :] - Tb)
    q_in_margin = float(np.sum(qsurf[yc > p.w / 2] * dys[yc > p.w / 2]))
    q_total = float(np.sum(qsurf * dys))
    r.kv("share of the heat leaving via the margin", q_in_margin / q_total, ".4f")
    r.kv("2-D energy balance (out / made)", q_total / (q3 * p.a * p.w / 2), ".6f")
    # distance from the meat edge where the surface flux is within 1 %
    q1d = q3 * p.a
    inside = [(p.w / 2 - y) for y, q in zip(yc, qsurf) if y < p.w / 2 and abs(q / q1d - 1) > 0.01]
    r.kv("surface flux differs >1 % within", max(inside) * 1e3 if inside else 0.0, ".2f",
         "mm of the meat edge")
    r.save("companion/ch19/expected/l_edge.txt")
    sel = yc > p.w / 2 - 8e-3
    write_csv("diagrams/data/ch19-edge.csv", ["y_mm", "q_rel", "T_centre", "T_wall"],
              [[(y - p.w / 2) * 1e3, q / q1d, tc, tw] for y, q, tc, tw, s in
               zip(yc, qsurf, T[0, :], Tb + qsurf / h, sel) if s])


def fv():
    p, q3, prod, h, Tb = base()
    exact = model.composite(q3, p.a, p.c, p.km, p.kc, h, Tb)["T"]["centre"]
    r = Report()
    r.kv("analytic meat centre (mean plate)", exact, ".6f", "C")
    rows = []
    prev = None
    for n in R("ch19.fv_meshes"):
        xc, T, Tc = model.fv_half_plate(n, n, q3, p.a, p.c, p.km, p.kc, h, Tb)
        ex0 = exact - q3 * xc[0] ** 2 / (2 * p.km)    # analytic at the first centre
        err = T[0] - ex0
        order = math.log2(prev / err) if prev else float("nan")
        rows.append([n, xc[0] * 1e6, T[0], ex0, err * 1e3, order])
        prev = err
    r.table(["cells", "x1 um", "FV first cell", "analytic", "err mK", "order"],
            rows, ["d", ".3f", ".6f", ".6f", "+.4f", ".2f"])
    r.kv("predicted err for 2 cells, q3 dx^2/(8k)", q3 * (p.a / 2) ** 2 / (8 * p.km) * 1e3,
         ".4f", "mK")
    r.save("companion/ch19/expected/l_fv.txt")


def transient():
    p, q3, prod, h, Tb = base()
    tc = R("ch19.transient_case")
    r = Report()
    t, Tc, Tw = model.fv_transient(16, 16, q3, q3 * (1 + tc["step_rel"]), p.a, p.c, p.km,
                                   p.kc, p.rho_m * p.cp_m, p.rho_c * p.cp_c, h, Tb,
                                   tc["t_end_s"], tc["nt"])
    rise = Tc[-1] - Tc[0]
    i63 = int(np.argmax(Tc - Tc[0] >= (1 - math.exp(-1)) * rise))
    r.kv("step of q'''", tc["step_rel"], ".2f")
    r.kv("centre rise at the end", rise, ".4f", "K")
    r.kv("time to 63.2 % of the rise (FV)", t[i63], ".4f", "s")
    # late-time decay constant of the remaining gap (first mode only)
    sel = (t > 0.10) & (t < 0.25)
    xc, Ts, _ = model.fv_half_plate(16, 16, q3 * (1 + tc["step_rel"]), p.a, p.c, p.km, p.kc,
                                    h, Tb)
    final = Ts[0]                       # new steady state, same mesh
    r.kv("new steady centre - old (FV)", final - Tc[0], ".4f", "K")
    slope = np.polyfit(t[sel], np.log(final - Tc[sel]), 1)[0]
    r.kv("late-time decay time of the gap (FV)", -1 / slope, ".4f", "s")
    L = p.a + p.c
    rc = (p.a * p.rho_m * p.cp_m + p.c * p.rho_c * p.cp_c) / L
    keff = L / (p.a / p.km + p.c / p.kc)
    Bi = h * L / keff
    lam = model.biot_roots(Bi, 3)
    tau = [L * L * rc / (keff * l * l) for l in lam]
    r.kv("half plate L = a + c", L * 1e3, ".3f", "mm")
    r.kv("mean rho c of the half plate", rc, ".4e", "J/(m3 K)")
    r.kv("series conductivity of the half plate", keff, ".2f", "W/(m K)")
    r.kv("Biot number h L / k", Bi, ".5f")
    r.line("roots of lambda tan(lambda) = Bi and mode time constants")
    r.table(["mode", "lambda", "tau s"], [[i + 1, l, tt] for i, (l, tt) in enumerate(zip(lam, tau))],
            ["d", ".6f", ".3e"])
    r.kv("lumped L rho c / h", L * rc / h, ".4f", "s")
    r.kv("lumped with conduction R (L rho c R_tot)", L * rc * (1 / h + p.a / (3 * p.km)
                                                                 + p.c / p.kc), ".4f", "s")
    r.kv("Ch 13 fuel-node time constant", read_kv("companion/ch13/expected/thermal_params.txt",
                                                  "fuel node time constant Cf/hA"), ".4f", "s")
    r.kv("conduction time a^2 rho c / k (meat)", p.a ** 2 * p.rho_m * p.cp_m / p.km * 1e3,
         ".3f", "ms")
    r.save("companion/ch19/expected/l_transient.txt")
    sel = np.linspace(0, len(t) - 1, 101).astype(int)
    write_csv("diagrams/data/ch19-transient.csv", ["t_s", "centre", "wall"],
              [[t[i], (Tc[i] - Tc[0]) / rise, (Tw[i] - Tw[0]) / (Tw[-1] - Tw[0])] for i in sel])


if __name__ == "__main__":
    edge()
    fv()
    transient()
