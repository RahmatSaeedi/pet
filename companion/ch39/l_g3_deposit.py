"""Lesson g3: removal on the way.  Radioactive decay in flight, and dry
deposition by source depletion, for a ground-reflected plume."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

net = ch.network()
r = Report()
u = 5.896   # wind at stack height, class D: the one wind of this plume
r.line("Decay in flight exp(-lam x / u), u = %.3f m/s (stack-height wind, class D)" % u)
rows = []
lam = {n: float(net.lam[net.index(n)]) for n in ("Kr-88", "I-134", "I-135", "Xe-133")}
lam["Ar-41"] = math.log(2.0) / c.ch32("ar41.half_life")["value"]
for nm, l in lam.items():
    rows.append([nm] + [m.decay_in_flight(l, x, u) for x in (300., 1000., 5000., 20000.)])
r.table(["nuclide", "300 m", "1 km", "5 km", "20 km"], rows, ["s"] + [".5f"] * 4)
r.line()
r.line("Depletion by dry deposition, class D, stack 30 m + rise 4 m, same u")
cls = "D"
H = ch.chi_q_at("D", 300.0, "vented")[2]
rows = []
for g in ("halogen", "alkali"):
    vd = c.reg("source_term.deposition_velocity")[g]
    row = [g, vd]
    for x in (300., 1000., 5000.):
        f = lambda xx: ch.sigmas(cls, xx)[1]
        row.append(m.deposition_depletion(vd, u, H, f, x))
    rows.append(row)
r.table(["group", "vd m/s", "300 m", "1 km", "5 km"], rows, ["s", ".4f", ".5f", ".5f", ".5f"])
r.line("depletion factor = Q(x)/Q0 remaining in the plume")
# grid convergence of the depletion integral at 5 km
vd = 0.005
f = lambda xx: ch.sigmas(cls, xx)[1]
vals = [m.deposition_depletion(vd, u, H, f, 5000., n) for n in (500, 1000, 2000, 4000)]
r.line("trapezoid with 500/1000/2000/4000 points (iodine, 5 km):")
r.line("  " + "  ".join(f"{v:.8f}" for v in vals))
d = [vals[i] - vals[i + 1] for i in range(3)]
r.line("successive differences: " + "  ".join(f"{v:.2e}" for v in d)
       + "  (ratios %.2f, %.2f)" % (d[0] / d[1], d[1] / d[2]))
c.save(r, "l_g3_deposit")
