"""Lesson c-combos: assembling combinations; sign of the seismic effect; three directions."""
import math

import common as c
from homayoun.report import Report

C = c.R("combos")
D, Lv, W, E = 120.0, 50.0, 20.0, 45.0     # effects in kN on one member (teaching)
r = Report()
r.line("effects: D 120, L 50, W 20, E +-45 kN (axial, compression positive)")
r.line("combo  gD   gL   gW   gE   E=+45   E=-45")
res = {}
for i in range(4):
    base = C["gD"][i] * D + C["gL"][i] * Lv + C["gW"][i] * W
    cp = base + C["gE"][i] * E
    cm = base - C["gE"][i] * E
    res[i] = (cp, cm)
    r.line(f"C{i+1}   {C['gD'][i]:4.1f} {C['gL'][i]:4.1f} {C['gW'][i]:4.1f} {C['gE'][i]:4.1f} {cp:8.1f} {cm:8.1f}")
allv = [x for v in res.values() for x in v]
r.kv("largest compression", max(allv), ".1f", "kN")
r.kv("smallest (tension if negative)", min(allv), ".1f", "kN")
r.line()
Ex, Ey, Ez = 45.0, 30.0, 20.0
srss = math.sqrt(Ex ** 2 + Ey ** 2 + Ez ** 2)
t = [(1.0, 0.4, 0.4), (0.4, 1.0, 0.4), (0.4, 0.4, 1.0)]
vals = [a * Ex + b * Ey + cc * Ez for a, b, cc in t]
r.line("three components of the seismic effect: Ex 45, Ey 30, Ez 20 kN")
r.kv("sum of absolute values", Ex + Ey + Ez, ".2f", "kN")
r.kv("SRSS of the three", srss, ".3f", "kN")
for k, v in enumerate(vals):
    r.kv(f"1.0 / 0.4 / 0.4 with leading component {k+1}", v, ".2f", "kN")
r.kv("largest of the three combinations", max(vals), ".2f", "kN")
r.kv("ratio 1-0.4-0.4 over SRSS", max(vals) / srss, ".4f")
r.kv("ratio sum of absolute over SRSS", (Ex + Ey + Ez) / srss, ".4f")
r.save(c.out("l_combo"))
c.publish(combo_max=max(allv), combo_min=min(allv), dir_srss=srss, dir_rule=max(vals), dir_abs=Ex + Ey + Ez)
