"""WE 45-5: load-combination exercise on one member, with direction combination."""
import math

import numpy as np

import common as c
from homayoun.report import Report

C = c.R("combos")
# [start: solve]
D, L, W = 120.0, 50.0, 20.0
Ex, Ey, Ez = 45.0, 30.0, 20.0
r = Report()
srss = math.sqrt(Ex ** 2 + Ey ** 2 + Ez ** 2)
rule = max(Ex + 0.4 * Ey + 0.4 * Ez, 0.4 * Ex + Ey + 0.4 * Ez,
           0.4 * Ex + 0.4 * Ey + Ez)
r.line("seismic effect E from three components: SRSS and 1.0/0.4/0.4")
r.kv("SRSS", srss, ".3f", "kN")
r.kv("1.0 / 0.4 / 0.4", rule, ".3f", "kN")
res = {}
for lab, E in (("SRSS", srss), ("1-0.4-0.4", rule)):
    r.line(f"E from {lab}: {E:.3f} kN")
    r.line("combo   E=+E     E=-E")
    for i in range(4):
        base = C["gD"][i] * D + C["gL"][i] * L + C["gW"][i] * W
        cp, cm = base + C["gE"][i] * E, base - C["gE"][i] * E
        res[(lab, i)] = (cp, cm)
        r.line(f"C{i+1}    {cp:8.2f} {cm:8.2f}")
hi = max(max(v) for k_, v in res.items() if k_[0] == "SRSS")
lo = min(min(v) for k_, v in res.items() if k_[0] == "SRSS")
hi2 = max(max(v) for k_, v in res.items() if k_[0] == "1-0.4-0.4")
lo2 = min(min(v) for k_, v in res.items() if k_[0] == "1-0.4-0.4")
r.line()
r.kv("largest compression (SRSS)", hi, ".2f", "kN")
r.kv("smallest (SRSS)", lo, ".2f", "kN")
r.kv("smallest (1-0.4-0.4)", lo2, ".2f", "kN")
r.kv("seismic share of C3 (E=+E, SRSS)", srss / res[("SRSS", 2)][0], ".4f")
r.kv("seismic share of C4 (E=-E, SRSS)",
     srss / abs(res[("SRSS", 3)][1]), ".4f")
# [end: solve]
r.save(c.out("we5"))
c.publish(we5_srss=srss, we5_rule=rule, we5_max=hi, we5_min=lo, we5_min_rule=lo2, we5_share=srss / res[("SRSS", 2)][0], we5_max_rule=hi2)
