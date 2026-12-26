"""Lesson f-spec-damp: the same record at three damping ratios; what scales."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
Ts = (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0)
zs = (0.02, 0.05, 0.10)
r = Report()
r.line("Sa (g) of the same record at three damping ratios")
r.line("  T s    z=0.02   z=0.05   z=0.10   Sa2/Sa5   Sa5/Sa10")
tab = {}
for T in Ts:
    w = 2 * math.pi / T
    v = [w * w * m.sdof_peaks(a, dt, w, z)[0] / G for z in zs]
    tab[T] = v
    r.line(f"{T:6.2f} {v[0]:8.4f} {v[1]:8.4f} {v[2]:8.4f} {v[0]/v[1]:9.4f} {v[1]/v[2]:9.4f}")
r.line()
r.line("candidate scalings of the 2 percent to 5 percent ratio (resonant limits)")
r.kv("harmonic resonance (5/2)", 5 / 2, ".4f")
r.kv("square root (5/2)^0.5", math.sqrt(5 / 2), ".4f")
r.kv("fourth-root-type (5/2)^0.25", (5 / 2) ** 0.25, ".4f")
sel = [tab[T][0] / tab[T][1] for T in (0.2, 0.3, 0.5, 1.0)]
r.kv("measured mean over T = 0.2 .. 1.0", float(np.mean(sel)), ".4f")
sel2 = [tab[T][1] / tab[T][2] for T in (0.2, 0.3, 0.5, 1.0)]
r.kv("measured mean 5/10 over the same T", float(np.mean(sel2)), ".4f")
r.kv("harmonic resonance (10/5)", 2.0, ".4f")
r.kv("exponent p in (5/2)^p from the 2/5 mean", math.log(np.mean(sel)) / math.log(2.5), ".4f")
r.kv("exponent p in 2^p from the 5/10 mean", math.log(np.mean(sel2)) / math.log(2.0), ".4f")
r.line()
r.line("rigid limit: ratio at the shortest period")
w = 2 * math.pi / 0.02
v = [w * w * m.sdof_peaks(a, dt, w, z)[0] / G for z in zs]
r.line(f"  T = 0.02: {v[0]:.4f} {v[1]:.4f} {v[2]:.4f}")
r.save(c.out("l_damp_spec"))
c.publish(dmp_ratio25=float(np.mean(sel)), dmp_ratio510=float(np.mean(sel2)), dmp_p25=math.log(np.mean(sel)) / math.log(2.5),
          dmp_p510=math.log(np.mean(sel2)) / math.log(2.0), dmp_rigid_ratio=v[0] / v[2])
