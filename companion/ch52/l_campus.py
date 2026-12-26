"""Lesson h-single: loading after the loss of one transformer, and fault level with the tie open or closed."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
g, t = c.GRID, c.TR
loads = c.all_loads()
P, Q, S = m.load_totals(loads)
u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
# [start: solve]
n1 = m.tr_nminus1_loading(S, t["S_kVA"], t["n_units"])
z1 = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"],
                       t["S_kVA"] * 1e3, t["u_k"], u_r)
z_src = complex(1e6 / (g["S_sc_mv_MVA"] * 1e6), 0)
import cmath
ang = math.atan(g["X_over_R_mv"])
zs = abs(z_src) * cmath.exp(1j * ang)
z_tr = z1 - zs
z_closed = zs + z_tr / 2
Ik_open = m.sc_current_kA(z1, 1e6, g["V_lv_V"], 1.0)
Ik_closed = m.sc_current_kA(z_closed, 1e6, g["V_lv_V"], 1.0)
# [end: solve]
r.kv("campus demand S (all classes)", S, ".1f", "kVA")
r.kv("loading of one unit with both in service", S / (2 * t["S_kVA"]) * 100, ".1f", "%")
r.kv("loading of one unit after losing the other", n1 * 100, ".1f", "%")
r.kv("planning ceiling after the loss", c.CMP["n_minus_1_load_max"] * 100, ".0f", "%")
r.kv("largest demand the pair can carry", c.CMP["n_minus_1_load_max"] * t["S_kVA"], ".0f", "kVA")
r.line()
r.kv("fault current, tie open", Ik_open, ".2f", "kA")
r.kv("fault current, tie closed", Ik_closed, ".2f", "kA")
r.kv("ratio closed / open", Ik_closed / Ik_open, ".3f")
r.kv("a closed tie would need breakers rated for", Ik_closed * 1.0, ".1f", "kA at least")
r.line()
r.line("sensitivities of the lesson (scalar impedance sum, recomputed here)")
zs_s = 1e6 / (g["S_sc_mv_MVA"] * 1e6)
zt_s = t["u_k"] * 1e6 / (t["S_kVA"] * 1e3)
def i_scalar(z):
    return 1.0 / (math.sqrt(3) * (g["V_lv_V"] / 1e3) * z)
r.kv("base case, tie open", i_scalar(zs_s + zt_s), ".2f", "kA")
r.kv("base case, tie closed", i_scalar(zs_s + zt_s / 2), ".2f", "kA")
r.kv("grid twice as strong, tie open", i_scalar(zs_s / 2 + zt_s), ".2f", "kA")
r.kv("  increase", (i_scalar(zs_s / 2 + zt_s) / i_scalar(zs_s + zt_s) - 1) * 100, ".1f", "%")
r.kv("  ratio closed / open", (zs_s / 2 + zt_s) / (zs_s / 2 + zt_s / 2), ".3f")
zt8 = 0.08 * 1e6 / (t["S_kVA"] * 1e3)
r.kv("u_k = 8 %, tie open", i_scalar(zs_s + zt8), ".2f", "kA")
r.kv("u_k = 8 %, tie closed", i_scalar(zs_s + zt8 / 2), ".2f", "kA")
r.kv("  decrease of the open case", (1 - i_scalar(zs_s + zt8) / i_scalar(zs_s + zt_s)) * 100, ".1f", "%")
r.save(c.out("l_campus"))
