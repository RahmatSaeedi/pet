"""Lesson d-forced: steady harmonic response, resonance, transmissibility."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

w = 20.0
r = Report()
r.line("amplification of u by a0/w^2 and of absolute acceleration, a0 cos(wt)")
r.line("  r     zeta=0.02        zeta=0.05        zeta=0.10")
r.line("      u-amp  abs-acc   u-amp  abs-acc   u-amp  abs-acc")
for rr in (0.25, 0.5, 0.8, 0.9, 1.0, 1.1, 1.2, math.sqrt(2.0), 2.0, 3.0):
    cells = []
    for zz in (0.02, 0.05, 0.10):
        cells.append(f"{m.harmonic_amp(rr, zz):6.3f} {m.transmissibility(rr, zz):6.3f}")
    r.line(f"{rr:5.3f} " + "   ".join(cells))
r.line()
r.line("u-curve peak at r_p = sqrt(1-2 zeta^2), height 1/(2 zeta sqrt(1-zeta^2))")
for zz in (0.02, 0.05, 0.10):
    rp = math.sqrt(1 - 2 * zz * zz)
    r.line(f"  zeta {zz:4.2f}: r_p {rp:.5f}  peak {m.harmonic_amp(rp, zz):8.4f}  1/(2 zeta) {1/(2*zz):8.4f}")
r.line()
# time stepping: base acceleration cos(wt) for many cycles, steady amplitude from the last cycles
dt = 0.0005
z = 0.05
r.line("time-stepping check of the steady amplitude (zeta 0.05, 60 s)")
res = []
for rr in (0.5, 1.0, 2.0):
    t = np.arange(0, 60.0, dt)
    a = np.cos(rr * w * t)
    u, v = m.sdof_history(a, dt, w, z)
    tail = u[int(40 / dt):]
    amp = float(np.max(np.abs(tail))) * w * w
    th = m.harmonic_amp(rr, z)
    res.append((rr, amp, th))
    r.line(f"  r {rr:4.2f}: stepping {amp:8.5f}  formula {th:8.5f}  relative diff {(amp-th)/th:+.2e}")
r.line()
r.line("cycles to build 90 percent of the resonant amplitude: n = ln(10)/(2 pi zeta)")
for zz in (0.02, 0.05, 0.10):
    r.line(f"  zeta {zz:4.2f}: n = {math.log(10)/(2*math.pi*zz):6.2f} cycles")
r.line()
r.line("isolation: transmissibility below 1 only for r > sqrt(2)")
r.kv("T at r = 3, zeta 0.05", m.transmissibility(3.0, 0.05), ".4f")
r.kv("T at r = 0.25, zeta 0.05", m.transmissibility(0.25, 0.05), ".4f")
r.save(c.out("l_forced"))
c.publish(forced_res=m.harmonic_amp(1.0, 0.05), forced_step=res[1][1], forced_step_diff=(res[1][1] - res[1][2]) / res[1][2],
          forced_T3=m.transmissibility(3.0, 0.05))
