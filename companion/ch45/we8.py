"""WE 45-8: frequency and damping of a cabinet from a sweep, then its acceleration on the roof."""
import math

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import Report

f0, z = 6.0, 0.04                       # hidden from the reader, tag c
r = Report()
fs = np.arange(5.4, 6.61, 0.1)
T = [m.transmissibility(f / f0, z) for f in fs]
for f, t in zip(fs, T):
    r.line(f"  f {f:4.1f} Hz   T {t:6.2f}")
pk = max(T)
lev = pk / math.sqrt(2)
i = [j for j in range(len(T) - 1) if (T[j] - lev) * (T[j + 1] - lev) < 0]
x = [float(np.interp(lev, *(zip(*sorted(((T[j], fs[j]), (T[j + 1], fs[j + 1])))) ))) for j in i]
r.line(f"level {lev:.2f}  crossings {x[0]:.3f} {x[1]:.3f} Hz  zeta {(x[1] - x[0]) / 2 / 6:.4f}")
_, a, dt = s.ground()
fl = s.floors(a, dt)
for g, zz in ((6.0, .04), (6.0, .03), (3.2, .04)):
    y = s.peak(fl[2], dt, g, zz)
    q = s.bolts(y)
    r.line(f"roof, f {g} Hz, zeta {zz}: {y:.3f} g  T {q[0]:.2f}  V {q[1]:.2f} kN  linear {q[2]:.3f}")
r.save(c.out("we8"))
