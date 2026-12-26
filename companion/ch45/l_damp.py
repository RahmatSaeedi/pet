"""Lessons g-damp: viscous, stiffness-proportional, hysteretic; Rayleigh damping; loop area."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

D = c.R("damping")
r = Report()
f1, f2 = D["zeta_rayleigh_pair_Hz"]
w1, w2 = 2 * math.pi * f1, 2 * math.pi * f2
a0, a1 = m.rayleigh(w1, w2, 0.05, 0.05)
r.kv("Rayleigh a0 (mass part)", a0, ".5f", "1/s")
r.kv("Rayleigh a1 (stiffness part)", a1, ".6f", "s")
r.kv("minimum at f = sqrt(a0/a1)/2pi", math.sqrt(a0 / a1) / 2 / math.pi, ".4f", "Hz")
r.kv("minimum damping ratio", math.sqrt(a0 * a1), ".5f")
r.line()
r.line("  f Hz   a0/(2w)    a1 w/2     Rayleigh   hysteretic   (zeta)")
for f in (1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0):
    w = 2 * math.pi * f
    r.line(f"{f:6.1f} {a0/(2*w):11.4f} {a1*w/2:12.4f} {m.rayleigh_zeta(a0,a1,w):10.4f} {0.05:12.4f}")
r.line()
M3, K3 = c.bldg3()
w, ph = m.modes(M3, K3)
r.line("damping the Rayleigh pair gives to the three modes of the building")
for i in range(3):
    r.line(f"  mode {i+1}: f {w[i]/2/math.pi:7.4f} Hz  zeta {m.rayleigh_zeta(a0,a1,w[i]):.5f}")
# modal damping check: C = a0 M + a1 K, phi^T C phi diagonal
Cm = a0 * M3 + a1 * K3
Cn = ph.T @ Cm @ ph
r.kv("phi^T C phi off-diagonal max", float(np.max(np.abs(Cn - np.diag(np.diag(Cn))))), ".2e")
r.kv("2 zeta w from diagonal, mode 1", float(Cn[0, 0]), ".6f")
r.kv("2 zeta w from formula, mode 1", 2 * m.rayleigh_zeta(a0, a1, w[0]) * w[0], ".6f")
r.line()
# energy dissipated per cycle: loop area by the shoelace rule against pi c w u0^2
mass, k = 2.0e5, 8.0e7
wn = math.sqrt(k / mass)
zz = 0.05
cc = 2 * zz * math.sqrt(k * mass)
u0 = 0.01
wf = 0.8 * wn
tt = np.linspace(0, 2 * math.pi / wf, 20001)
u = u0 * np.sin(wf * tt)
v = u0 * wf * np.cos(wf * tt)
fs = k * u + cc * v
area = 0.5 * abs(np.sum(u[:-1] * fs[1:] - u[1:] * fs[:-1]))
r.kv("loop area by shoelace", area, ".6e", "J")
r.kv("pi c w u0^2", math.pi * cc * wf * u0 ** 2, ".6e", "J")
Es = 0.5 * k * u0 ** 2
r.kv("peak strain energy", Es, ".6e", "J")
zeq = m.hyst_equiv_zeta(area, Es)
r.kv("dE / (4 pi Es)", zeq, ".6f")
r.kv("c w_f / (2 k) = zeta w_f / w_n", zz * wf / wn, ".6f")
r.kv("zeta at resonance (w_f = w_n)", zz, ".4f")
r.line()
r.line("equivalent viscous ratio of an elastic-plastic loop, 2(mu-1)/(pi mu)")
for mu in (1.0, 1.5, 2.0, 4.0, 8.0):
    r.line(f"  mu {mu:3.1f}: {m.eqz_ep(mu):.4f}")
r.line("limit mu -> infinity: 2/pi")
r.kv("2/pi", 2 / math.pi, ".4f")
r.save(c.out("l_damp"))
c.publish(ray_offdiag=float(np.max(np.abs(Cn - np.diag(np.diag(Cn))))), damp_a0=a0, damp_a1=a1, damp_min=math.sqrt(a0 * a1), damp_z_mode1=m.rayleigh_zeta(a0, a1, w[0]),
          damp_z_mode2=m.rayleigh_zeta(a0, a1, w[1]), damp_z_mode3=m.rayleigh_zeta(a0, a1, w[2]), loop_area=area,
          loop_formula=math.pi * cc * wf * u0 ** 2, loop_zeq=zeq, loop_zeq_formula=zz * wf / wn, zeq_mu2=m.eqz_ep(2.0))
