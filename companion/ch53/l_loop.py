"""Lesson c-ctl: a control loop must be STABLE, a protection channel must WORK.
A loop x[k+1] = x[k] - g x[k-d] with d samples of delay: stability boundary."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
r.line("loop x[k+1] = x[k] - g x[k-d]: critical gain 2 sin(pi/(2(2d+1)))")
r.line("two routes: closed form, and largest root of z^(d+1) - z^d + g = 0")
rows = []
for d in range(0, 5):
    gc = m.loop_critical_gain(d)
    rho_lo = m.loop_spectral_radius(0.95 * gc, d)
    rho_hi = m.loop_spectral_radius(1.05 * gc, d)
    rows.append([d, gc, rho_lo, rho_hi])
r.table(["d", "g_crit", "rho(0.95g)", "rho(1.05g)"], rows,
        ["d", ".5f", ".5f", ".5f"], [3, 9, 11, 11])
r.line()
r.line("hand check d=1: z^2 - z + g = 0 has |z| < 1 iff 0 < g < 1")
g = 0.9
z = [(1 + s * complex(1 - 4 * g) ** 0.5) / 2 for s in (1, -1)]
r.kv("g = 0.9 roots modulus", abs(z[0]), ".5f")
g = 1.1
z = [(1 + s * complex(1 - 4 * g) ** 0.5) / 2 for s in (1, -1)]
r.kv("g = 1.1 roots modulus", abs(z[0]), ".5f")
r.line()
r.line("time response, 20 samples, start x = 1 (d = 1)")
for g in (0.5, 0.9, 1.1):
    x = m.loop_run(g, 1, 20)
    r.line(f"g={g:3.1f}: x[20]= {x[20]:10.4f}  max|x| over 20 = {abs(x).max():8.4f}")
r.line()
r.line("how much gain each sample of delay costs (fraction of the d=0 limit)")
for d in range(0, 5):
    r.kv(f"d = {d}", m.loop_critical_gain(d) / m.loop_critical_gain(0), ".4f")
r.save(c.out("l_loop"))
c.publish(loop_gcrit_d1=m.loop_critical_gain(1), loop_gcrit_d2=m.loop_critical_gain(2))
