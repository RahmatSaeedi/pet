"""Lesson c-three: three-phase power is constant; line current; neutral current."""
import cmath
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
th, pa, pb, pc, ps = m.three_phase_power_samples(
    1.0, 1.0, math.radians(30), 12)
# [end: solve]
r.line("instantaneous power in pu of Vm Im: phase a, b, c and sum (30 deg lag)")
r.table(["deg", "p_a", "p_b", "p_c", "sum"],
        [[math.degrees(t), a, b, cc, s] for t, a, b, cc, s in zip(th, pa, pb, pc, ps)],
        [".0f", ".4f", ".4f", ".4f", ".4f"])
r.kv("expected 3/2 cos phi", 1.5 * math.cos(math.radians(30)), ".4f")
r.line()
VL = c.GRID["V_lv_V"]
I = m.line_current(100e3, VL, 0.9)
r.kv("I_line for 100 kW at pf 0.9, 400 V", I, ".2f", "A")
r.kv("same load, single phase 230 V", 100e3 / (230 * 0.9), ".2f", "A")
a = cmath.rect(1, 0); b = cmath.rect(1, -2 * math.pi / 3); cc = cmath.rect(1, 2 * math.pi / 3)
r.kv("|Va - Vb| / |Va|", abs(a - b), ".5f")
r.kv("sqrt 3", math.sqrt(3), ".5f")
In = m.neutral_current(40 * a, 10 * b, 10 * cc)
r.kv("neutral current, 40/10/10 A", abs(In), ".2f", "A")
r.save(c.out("l_three"))
