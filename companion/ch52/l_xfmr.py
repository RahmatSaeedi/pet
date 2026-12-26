"""Lesson d-xfmr: transformer rating, impedance, regulation, efficiency."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
S = c.TR["S_kVA"]
# [start: solve]
I_lv = m.tr_rated_current(S, 400.0)
I_mv = m.tr_rated_current(S, 20e3)
u_r, u_x = m.tr_r_x(c.TR["u_k"], c.TR["P_k_kW"], S)
I_fault_inf = I_lv / c.TR["u_k"]
# [end: solve]
r.kv("rated current, 400 V side", I_lv, ".1f", "A")
r.kv("rated current, 20 kV side", I_mv, ".2f", "A")
r.kv("ratio of currents", I_lv / I_mv, ".3f")
r.kv("u_r = Pk / S", u_r, ".5f")
r.kv("u_x = sqrt(u_k^2 - u_r^2)", u_x, ".5f")
r.kv("fault current at LV, stiff source", I_fault_inf / 1e3, ".2f", "kA")
r.line()
r.line("voltage drop at load, pf 0.85 lagging")
rows = []
for ld in (0.5, 0.8, 1.0):
    dv = m.tr_regulation(u_r, u_x, ld, 0.85)
    ex = m.tr_regulation_exact(u_r, u_x, ld, 0.85)
    rows.append([ld, dv * 100, ex * 100])
r.table(["loading", "approx %", "exact %"], rows, [".2f", ".4f", ".4f"])
r.line()
for ld in (0.25, 0.5, 0.75, 1.0):
    r.kv(f"efficiency at loading {ld}", 100 * m.tr_efficiency(S, c.TR["P0_kW"], c.TR["P_k_kW"], ld, 0.9), ".3f", "%")
ld_opt = math.sqrt(c.TR["P0_kW"] / c.TR["P_k_kW"])
r.kv("loading of best efficiency", ld_opt, ".4f")
r.save(c.out("l_xfmr"))
