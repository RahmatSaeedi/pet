"""The puzzle: two identical boxes, quarter-g ground. One cause switched off at a time; 400 records; coupled model."""
import math

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import Report, write_csv

t, a, dt = s.ground()
fl = s.floors(a, dt)
r = Report()
r.kv("ground peak (Ch 42, 475 a)", s.pga(a), ".4f", "g")
r.line("floor peaks 1, 2, 3 (g) .......... " + "  ".join(f"{s.pga(x):.4f}" for x in fl))
r.kv("roof peak / ground peak", s.pga(fl[2]) / s.pga(a), ".3f")
r.kv("box weight", s.W, ".3f", "kN")
r.kv("uplift onset B/(2h), no vertical", s.SK["width_m"] / 2 / s.SK["h_cg_m"], ".3f", "g")
r.line()
r.line("case                          a g    T kN   V kN   linear ellipse")
f0, z0, zh, fs, hl = s.F, s.Z, s.P["zeta_high"], s.P["f_stiff_Hz"], s.P["h_low_m"]
cases = [("ground, 4 Hz", s.peak(a, dt), None), ("roof, 4 Hz", s.peak(fl[2], dt), None),
         ("ground, rigid", s.pga(a), None), ("roof, rigid", s.pga(fl[2]), None), ("roof, 30 Hz", s.peak(fl[2], dt, fs), None),
         ("roof, damping 0.10", s.peak(fl[2], dt, f0, zh), None), ("roof, mass at 0.5 m", s.peak(fl[2], dt), hl),
         ("floor 1, 4 Hz", s.peak(fl[0], dt), None), ("floor 2, 4 Hz", s.peak(fl[1], dt), None)]
for n, g_, h in cases:
    q = s.bolts(g_, h)
    r.line(f"{n:<26} {g_:6.3f} {q[0]:7.2f} {q[1]:6.2f} {q[2]:7.3f} {q[3]:7.3f}")
ag, ar = cases[0][1], cases[1][1]
r.kv("box / its floor: ground", ag / s.pga(a), ".3f")
r.kv("box / its floor: roof", ar / s.pga(fl[2]), ".3f")
r.kv("upper box / lower box", ar / ag, ".3f")
lin1 = (1 + 13.08 * 0.8 / 30) / (13.08 / 30 + 9.81 / 25)
r.kv("linear sum = 1 at", lin1, ".3f", "g")
r.line()
r.line("box frequency sweep, damping 0.03: peak acceleration (g)")
r.line(" f Hz   ground   roof   linear(roof)")
for f in (2.0, 2.5, 3.0, 3.183, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 15.0, 30.0):
    x, y = s.peak(a, dt, f), s.peak(fl[2], dt, f)
    r.line(f"{f:6.3f} {x:7.3f} {y:7.3f} {s.bolts(y)[2]:9.3f}")
write_csv("diagrams/data/ch45-story.csv", ["f", "ground", "roof"],
          [[f, s.peak(a, dt, f), s.peak(fl[2], dt, f)] for f in np.logspace(0, math.log10(30), 140)])
r.line()
r.line("building frequencies multiplied by x; box 4 Hz on the roof")
for x in s.P["freq_scales"]:
    y = s.peak(s.floors(a, dt, x)[2], dt)
    r.line(f"  x {x:4.2f}  f1 {3.1831 * x:5.2f} Hz  a {y:6.3f} g  linear {s.bolts(y)[2]:6.3f}")
r.line()
r.line("box as a fourth mass that pushes back on the roof")
for f in (4.0, 3.183):
    y, y0 = s.coupled(a, dt, f), s.peak(fl[2], dt, f)
    r.line(f"  f {f:5.3f} Hz: alone {y0:6.3f} g  coupled {y:6.3f} g  linear {s.bolts(y)[2]:6.3f}")
    c.publish(**{f"story_cpl_{'tuned' if f < 3.5 else '4'}": y})
r.kv("box mass / building mass", s.SK["mass_kg"] / 5.5e5, ".4f")
r.line()
n = s.P["n_records"]
R = []
for i in range(1, n + 1):
    _, b, _ = s.ground(s.P["seed0"] + i)
    f_ = s.floors(b, dt)
    R.append([s.peak(b, dt), s.pga(f_[2]), s.peak(f_[2], dt)])
R = np.array(R)
lin = np.array([[s.bolts(x)[2] for x in row] for row in R])
ell = np.array([[s.bolts(x)[3] for x in row] for row in R])
ten = np.array([[s.bolts(x)[0] > 0 for x in row] for row in R])
r.line(f"{n} random records of the same recipe, each scaled to {s.A0:.4f} g")
r.line("case            mean g    sd   se(mean)  tension>0  linear>1  ellipse>1")
for j, nm in enumerate(("ground 4 Hz", "roof rigid", "roof 4 Hz")):
    r.line(f"{nm:<13} {R[:, j].mean():7.3f} {R[:, j].std(ddof=1):6.3f} {R[:, j].std(ddof=1) / n ** .5:8.4f} {ten[:, j].mean():10.4f} {(lin[:, j] > 1).mean():9.4f} {(ell[:, j] > 1).mean():9.4f}")
p = (ell[:, 2] > 1).mean()
r.kv("standard error of the ellipse share", (p * (1 - p) / n) ** .5, ".4f")
r.kv("smallest upper / lower box ratio", (R[:, 2] / R[:, 0]).min(), ".3f")
r.kv("mean upper / lower box ratio", (R[:, 2] / R[:, 0]).mean(), ".3f")
write_csv("diagrams/data/ch45-records.csv", ["x", "g4", "r0", "r4"], [[(i + .5) / n, *[np.sort(R[:, j])[i] for j in range(3)]] for i in range(n)])
write_csv("diagrams/data/ch45-shake.csv", ["t", "ground", "roof", "low", "up"],
          [[t[i], a[i] / s.G, fl[2][i] / s.G, x, y] for i, x, y in zip(range(0, 2801), m.abs_acc(a, dt, 8 * math.pi, .03) / s.G, m.abs_acc(fl[2], dt, 8 * math.pi, .03) / s.G) if i % 2 == 0])
u1, _ = m.sdof_history(a, dt, 8 * math.pi, .03)
u2, _ = m.sdof_fast(a, dt, 8 * math.pi, .03)
c.publish(story_low=ag, story_up=ar, story_lin_up=s.bolts(ar)[2], fast_diff=float(np.max(np.abs(u1 - u2)) / np.max(np.abs(u1))))
r.save(c.out("l_story"))
