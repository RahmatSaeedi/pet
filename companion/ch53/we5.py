"""WE 53-5: transport delay in a sampled control loop (A-1040, not a facility)."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
rows = []
for d in range(0, 5):
    gc = m.loop_critical_gain(d)
    rows.append([d, gc, gc / m.loop_critical_gain(0),
                 m.loop_spectral_radius(0.9 * gc, d),
                 m.loop_spectral_radius(1.1 * gc, d)])
# [end: solve]
r.table(["d", "g_crit", "fraction of d=0", "rho(0.9g)", "rho(1.1g)"], rows,
        ["d", ".5f", ".4f", ".5f", ".5f"], [3, 9, 15, 10, 10])
r.kv("hand d=1: g_crit", 1.0, ".5f")
r.kv("hand d=2: 2 sin(pi/10)", 2 * math.sin(math.pi / 10), ".5f")
r.kv("gain margin factor at g = 0.5, d = 1", m.loop_critical_gain(1) / 0.5, ".3f")
r.kv("same gain, d = 3: g/g_crit", 0.5 / m.loop_critical_gain(3), ".4f")
r.save(c.out("we5"))
c.publish(we5_gc1=m.loop_critical_gain(1), we5_gc3=m.loop_critical_gain(3))
