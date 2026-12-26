"""Lesson d-duhamel: pulses, Duhamel against the exact recurrence."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
w = 2 * math.pi / 0.4
T = 0.4
dt = 0.0005
r.line("rectangular pulse a0 of duration td, undamped oscillator T = 0.4 s")
r.line("peak |u| over a0/w^2: exact 2 sin(pi td/T) if td < T/2, else 2")
r.line("td/T    stepping   exact")
chk = []
for ratio in (0.1, 0.25, 0.5, 1.0, 1.5, 2.0):
    N = int(round(ratio * T / dt))
    n = int(round(5 * T / dt))
    a = np.zeros(n)
    a[:N] = 1.0
    td_eff = (N - 0.5) * dt     # the sampled pulse ends on a linear ramp
    sd = m.sdof_peaks(a, dt, w, 0.0)[0] * w * w
    ex = 2 * math.sin(w * td_eff / 2) if w * td_eff / 2 < math.pi / 2 else 2.0
    r.line(f"{ratio:4.2f} {sd:11.5f} {ex:9.5f}")
    chk.append((ratio, sd, ex))
r.line()
r.line("record of Chapter 45 (PGA from Chapter 42), zeta 0.05: peak |u| in mm")
t, a, dt2 = c.motion()
r.line("T s     recurrence    Duhamel   rel diff")
rel = []
for T_ in (0.1, 0.3, 1.0):
    w_ = 2 * math.pi / T_
    s1 = m.sdof_peaks(a, dt2, w_, 0.05)[0]
    s2 = m.duhamel_peak(a, dt2, w_, 0.05)
    rel.append((s2 - s1) / s1)
    r.line(f"{T_:4.2f} {s1*1000:12.5f} {s2*1000:11.5f} {(s2-s1)/s1:+10.2e}")
r.kv("peak ground acceleration", c.PGA_G, ".4f", "g (Chapter 42)")
r.kv("n samples, dt", len(a), "d")
r.save(c.out("l_duhamel"))
c.publish(duh_rel_01=rel[0], duh_rel_03=rel[1], duh_rel_10=rel[2], pulse_half=chk[2][1])
