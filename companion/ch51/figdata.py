"""Data of the Chapter 51 figures (diagrams/data/ch51-*.csv), all from the chapter's model functions."""
import math

import numpy as np

import common as c
import fans as fn
import model as m
from homayoun.report import write_csv

NET, SH, OP, FN, F = c.R("network"), c.R("shared"), c.R("opening"), c.R("fan"), c.R("filter")
V = c.V()


def w(name, head, rows):
    write_csv(f"diagrams/data/ch51-{name}.csv", head, rows, ".5g")


w("oneroom", ["dp", "q"], [[p, 1e3 * m.orifice_Q(0.034, p, OP["Cd"], OP["rho_air_kg_m3"])] for p in np.linspace(0, 12, 121)])

H = c.R("hall")
dp = np.linspace(0.5, 60, 100)
CL = m.leak_coefficient(H["leak_Q_ref_m3_h"], H["dP_ref_Pa"], H["leak_exponent"]) if "leak_Q_ref_m3_h" in H else V["leak_Q20"] / 20 ** H["leak_exponent"]
w("leak", ["p", "q", "lp", "lq"], [[p, CL * p ** H["leak_exponent"], math.log(p), math.log(CL * p ** H["leak_exponent"])] for p in dp])
pts = [(10, 552), (20, 866), (30, 1151), (40, 1437), (50, 1585)]
w("leakpts", ["p", "q", "lp", "lq"], [[p, q, math.log(p), math.log(q)] for p, q in pts])

A0, q0, k = FN["dp0_Pa"], FN["q0_m3_s"], FN["k_sys_Pa_per_m3s2"]
w("fan", ["q", "fan", "clean", "loaded"], [[q, A0 * (1 - (q / q0) ** 2), k * q * q + 250 * q, k * q * q + 500 * q] for q in np.linspace(0, q0, 121)])

lab, cell, new, kd = fn.base_fans(c.R)
tau, rows = SH["fan_tau_s"], []
base = m.solve_cascade(NET, OP["Cd"], OP["rho_air_kg_m3"])[0]
for t in np.linspace(0, 12, 61):
    s = 1 / (1 + t / tau)
    p = fn.solve(NET, [dict(lab, s=s), dict(cell, s=s)], kd)[0]
    p3 = fn.solve(NET, [dict(lab, s=s), dict(cell, s=s)], kd, supply=NET["supply_corridor_m3_s"] * s)[0]
    rows.append([t, p["h"], base[2] * s * s, p3["h"]])
w("coast", ["t", "a", "b", "c"], rows)
w("gauges", ["row", "out", "lab"], [[6 - i, V[f"T{i}_ph"], V[f"T{i}_pl"] - V[f"T{i}_ph"]] for i in range(6)])

rows = []
for t in np.linspace(0, 40, 161):
    C = 12.5 * (1 - math.exp(-t / 5)) if t <= 20 else 12.5 * (1 - math.exp(-4)) * math.exp(-(t - 20) / 5)
    rows.append([t, C])
w("mix", ["t", "c"], rows)
lF, lC = math.log(2) / c.half_life_s("F-18") * 60, math.log(2) / c.half_life_s("C-11") * 60
w("hold", ["t", "f", "c"], [[t, math.exp(-lF * t), math.exp(-lC * t)] for t in np.linspace(0, 120, 121)])

la = math.log(2) / c.hv(32, "ar41.half_life") * 3600
R0, Vh = V["ar_C"] * 4000 * (la + 2) / la, 4000.0
w("argon", ["n", "c", "r"], [[n, la * R0 / ((la + n) * Vh) / 1e3, la * R0 * n / (la + n) / 3600 / 1e3] for n in np.linspace(0.2, 8, 79)])
ln = V["n16_lam"]
w("n16", ["t", "pipe", "tank"], [[t, math.exp(-ln * t), 1 / (1 + ln * t)] for t in np.linspace(0, 60, 121)])
w("cloud", ["r", "s"], [[r, 1 - math.exp(-0.03136 / 9.847 * r)] for r in np.linspace(0, 1000, 201)])
ds = np.exp(np.linspace(math.log(0.05), math.log(0.6), 121))
F2 = dict(F, face_velocity_cm_s=2 * F["face_velocity_cm_s"])
w("pen", ["d", "p", "p2"], [[d, m.filter_P(d, F), m.filter_P(d, F2)] for d in ds])
rows = []
for d in np.exp(np.linspace(math.log(0.05), math.log(0.6), 121)):
    e = m.single_fibre(d, F)
    rows.append([d, e[0], e[1], sum(e)])
w("single", ["d", "diff", "inter", "sum"], rows)
w("bed", ["t", "a", "b", "c"], [[t, math.exp(40 * t), math.exp(20 * t), math.exp(4 * t)] for t in np.linspace(0, 0.4, 41)])
w("clean", ["n", "a", "b"], [[n, 2e5 * 3600 / 60 / n, 2e4 * 3600 / 60 / n] for n in np.exp(np.linspace(math.log(4), math.log(400), 80))])
g = lambda x, mu, s: math.exp(-(x - mu) ** 2 / 2 / s / s) / s / math.sqrt(2 * math.pi)   # noqa: E731
s0, LD = math.sqrt(12), 14.1
w("limit", ["x", "a", "b"], [[x, g(x, 0, s0), g(x, LD, math.sqrt(12 + LD))] for x in np.linspace(-12, 32, 177)])
print("figure data of Chapter 51 written")
