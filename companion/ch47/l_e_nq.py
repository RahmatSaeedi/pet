"""Lesson e-nq: Prandtl's Nq and the log-spiral geometry; kinematic upper bounds
with n rigid blocks converge to it from above."""
import math
import time

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
r.line("Nq = exp(pi tan phi) tan^2(45 + phi/2)")
r.line("  phi   Nq       Kp^2      exp(pi tan phi)")
for phi in (0, 10, 20, 25, 30, 34, 40):
    r.line(f"  {phi:3d}  {m.nq_prandtl(phi):8.4f}  {m.kp(phi) ** 2:8.4f}  {math.exp(math.pi * math.tan(math.radians(phi))):8.4f}")
r.line()
phi = 30.0
r.kv("spiral growth over a quarter turn", math.exp(math.pi / 2 * math.tan(math.radians(phi))), ".4f")
r.kv("Prandtl Nq (30 deg)", m.nq_prandtl(phi), ".5f")
r.line()
r.line("kinematic upper bound, n blocks per side (spiral radii)")
r.line("   n    Nq_UB     UB / Prandtl   psi, fan opening, beta (deg)")
res = {}
for n in (1, 2, 4, 8, 16):
    val, x = m.ub_factor(phi, n, "q", False, restarts=3)
    res[n] = val
    r.line(f"  {n:2d}  {val:8.4f}   {val / m.nq_prandtl(phi):9.5f}   {math.degrees(x[0]):6.2f} {math.degrees(x[1] - math.pi - x[0]):7.2f} {math.degrees(x[2]):6.2f}")
ex = m.nq_prandtl(phi)
r.line()
r.line("   n   error = UB - Nq   error ratio e(n/2)/e(n)")
prev = None
for n in (1, 2, 4, 8, 16):
    e = res[n] - ex
    r.line(f"  {n:2d}   {e:10.5f}   " + ("" if prev is None else f"{prev / e:10.3f}"))
    prev = e
rich = res[16] - (res[8] - res[16]) / 3.0
r.kv("Richardson estimate (order 2) from n = 8, 16", rich, ".4f")
r.kv("Prandtl", ex, ".4f")
r.save(c.out("l_e_nq"))
c.publish(Nq30=ex, Nq30_ub1=res[1], Nq30_ub2=res[2], Nq30_ub4=res[4], Nq30_ub8=res[8], Nq30_ub16=res[16],
          Nq30_rich=rich, Nq0=m.nq_prandtl(0.0), Nq20=m.nq_prandtl(20.0), Nq34=m.nq_prandtl(34.0), Nq40=m.nq_prandtl(40.0))
