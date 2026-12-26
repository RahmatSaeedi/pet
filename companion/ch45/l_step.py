"""Lesson d-eom: a mass on a spring stepped by hand; lessons d-base and d-forced: small numbers."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

r = Report()
k, mass, dt = 400.0, 4.0, 0.05
x, v = 0.10, 0.0
r.line("m 4 kg, k 400 N/m, start 10 cm, step 0.05 s; speed kept at mid-step")
r.line("  t s     x cm    force N    a m/s2   v (next half) m/s   exact x cm")
for i in range(14):
    a = -k * x / mass
    v = v + a * (dt / 2 if i == 0 else dt)
    r.line(f"{i * dt:5.2f} {100 * x:8.3f} {-k * x:9.2f} {a:9.3f} {v:12.4f} {10 * math.cos(10 * i * dt):17.3f}")
    x += v * dt
r.kv("period 2 pi sqrt(m/k)", 2 * math.pi / 10, ".4f", "s")
write_csv("diagrams/data/ch45-free.csv", ["t", "u0", "u5", "env"],
          [[q, 10 * math.cos(20 * q), 10 * math.exp(-q) * (math.cos(19.975 * q) + .05 * math.sin(19.975 * q)), 10 * math.exp(-q)] for q in np.linspace(0, 2, 401)])
r.line()
r.line("harmonic support: absolute acceleration of the box over that of the support")
for f in (0.5, 1.0, 2.0, 3.0, 4.0, 8.0):
    r.line(f"  support 3.183 Hz, box {f:4.1f} Hz: T = {m.transmissibility(3.1831 / f, .03):7.3f}")
r.line("growth at resonance: share of steady value after n cycles, 1-exp(-2 pi z n)")
for z in (0.03, 0.05, 0.10):
    r.line(f"  zeta {z:4.2f}: " + "  ".join(f"n={n}: {1 - math.exp(-2 * math.pi * z * n):.3f}" for n in (1, 2, 5, 10, 20)))
write_csv("diagrams/data/ch45-trans.csv", ["r", "z3", "z10", "z30"], [[q, *[m.transmissibility(q, z) for z in (.03, .10, .30)]] for q in np.concatenate([np.linspace(0, .9, 46), np.linspace(.905, 1.1, 40), np.linspace(1.12, 3, 95)])])
q = np.linspace(0, 12, 601)
write_csv("diagrams/data/ch45-grow.csv", ["n", "u", "e"], [[a, math.sin(2 * math.pi * a) * (1 - math.exp(-2 * math.pi * .05 * a)), 1 - math.exp(-2 * math.pi * .05 * a)] for a in q])
r.line()
r.line("step load on an undamped spring: peak / static, exact 2")
w = 10.0
u, _ = m.sdof_history(np.full(2001, -1.0), 0.001, w, 0.0)
r.kv("stepping", float(u.max()) * w * w, ".6f")
c.publish(step_dlf=float(u.max()) * w * w)
write_csv("diagrams/data/ch45-step.csv", ["t", "u"], [[i * .001, u[i] * w * w] for i in range(0, 1501, 5)])
r.save(c.out("l_step"))
