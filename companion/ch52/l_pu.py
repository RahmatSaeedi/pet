"""Lesson c-pu: per-unit bases and base change."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
S_b = 1.0e6                                  # VA
for V_b in (20e3, 400.0):
    I_b, Z_b = m.bases(S_b, V_b)
    r.kv(f"V_base {V_b:.0f} V: I_base", I_b, ".2f", "A")
    r.kv(f"V_base {V_b:.0f} V: Z_base", Z_b, ".4f", "ohm")
z_tr_own = c.TR["u_k"]                       # on 1600 kVA
z_tr_1M = m.pu_change_base(z_tr_own, 1.6e6, S_b, 400.0, 400.0)
# [end: solve]
r.kv("transformer 6 % on 1.6 MVA, on 1 MVA", z_tr_1M, ".5f", "pu")
S_sc = c.GRID["S_sc_mv_MVA"] * 1e6
r.kv("grid 250 MVA on 1 MVA", S_b / S_sc, ".5f", "pu")
I_b, Z_b = m.bases(S_b, 400.0)
r.kv("6 % transformer in ohm at 400 V", z_tr_1M * Z_b, ".6f", "ohm")
r.kv("check: u_k V^2 / S_n", 0.06 * 400.0 ** 2 / 1.6e6, ".6f", "ohm")
r.save(c.out("l_pu"))
