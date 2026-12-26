"""Data of the figures that no lesson program writes itself."""
import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import write_csv
from l_loca import pool

m = c.own
# dry core, first minutes: adiabatic bound and the lossy case of l_dry
A, H, a, Cd, _, _, zt = pool()
t0 = m.drain_time(A, a, H, zt, Cd)
dc = data.reg("ch37.dry_core")
th = c.c13.thermal_parts()
g = t0 + np.linspace(0.0, 600.0, 1201)
tt = np.geomspace(60.0, 3.0e6, 200)
rat = s.decay_ratio(tt)
P = lambda x: float(np.interp(np.log(x), np.log(tt), rat)) * c.P_NOM  # noqa: E731
h, eps = float(dc["h_air_W_m2K"]), float(dc["emissivity"])
Ta = m.heatup(g, P, th["Cf"], 38.0)
Tl = m.heatup(g, P, th["Cf"], 38.0, h_A=h * th["area"], eps_A=eps * th["area"], T_amb=38.0)
write_csv("diagrams/data/ch37-dry.csv", ["t_min", "adiabatic", "lossy"],
          [[(g[k] - t0) / 60, Ta[k], Tl[k]] for k in range(0, len(g), 20)])
# frequency strip of the teaching catalogue: stacked where frequencies agree
seen, rows = {}, []
for e in data.reg("ch37.pie_catalogue"):
    k = round(float(np.log10(e["f"])), 3)
    seen[k] = seen.get(k, 0) + 1
    rows.append([e["f"], seen[k]])
write_csv("diagrams/data/ch37-freq.csv", ["f", "n"], rows)
# fast benchmark loss of flow (tau 1 s, 12 MW), the first 20 s: both peaks
x = s.lof(tau=1.0, t_end=30.0)
assert x["trip"] < 1.0 and x["t"][-1] >= 25.0
write_csv("diagrams/data/ch37-fast.csv", ["t", "flow", "mean"],
          [[x["t"][k], x["W"][k] / x["W"][0], x["Tf"][k]]
           for k in range(0, len(x["t"]), 10) if x["t"][k] <= 20.0])
