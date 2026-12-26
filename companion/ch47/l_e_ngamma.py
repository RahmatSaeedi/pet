"""Lesson e-ngamma: the weight term N_gamma from kinematic upper bounds with n blocks
per side and free spiral radii; convergence in n; dependence on phi."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
r.line("weighty soil, strip footing on the surface: N_gamma upper bounds")
r.line("(c = 0, q = 0, associated flow; radii of the rays free)")
r.line("   n   N_gamma_UB (spiral radii)   N_gamma_UB (free radii)")
sp, fr = {}, {}
for n in (1, 2, 4, 8):
    sp[n] = m.ub_factor(30.0, n, "gamma", False, restarts=3)[0]
    fr[n] = m.ub_factor(30.0, n, "gamma", True, restarts=2)[0]
    r.line(f"  {n:2d}   {sp[n]:14.4f}              {fr[n]:14.4f}")
r.line()
r.line("   n   decrease free(n/2) - free(n)   ratio of successive decreases")
prev = None
dec = {}
for n in (2, 4, 8):
    dec[n] = fr[n // 2] - fr[n]
    r.line(f"  {n:2d}   {dec[n]:12.4f}   " + ("" if prev is None else f"{prev / dec[n]:10.3f}"))
    prev = dec[n]
rich = fr[8] - dec[8] / 3.0
r.kv("estimate of the n -> infinity bound (order 2 in 1/n)", rich, ".3f")
r.line()
r.line("dependence on phi, n = 4, free radii")
r.line("  phi   N_gamma_UB   N_q (exact)   N_gamma/N_q")
tab = {}
for phi in (20.0, 25.0, 30.0, 35.0, 40.0):
    v = m.ub_factor(phi, 4, "gamma", True, restarts=2)[0]
    tab[phi] = v
    r.line(f"  {phi:3.0f}   {v:10.3f}   {m.nq_prandtl(phi):10.3f}   {v / m.nq_prandtl(phi):9.3f}")
r.line()
r.kv("d ln N_gamma / d phi, 30 -> 35 deg", math.log(tab[35.0] / tab[30.0]) / 5.0, ".4f", "per deg")
r.kv("d ln N_q / d phi, 30 -> 35 deg", math.log(m.nq_prandtl(35.0) / m.nq_prandtl(30.0)) / 5.0, ".4f", "per deg")
r.kv("N_gamma(35)/N_gamma(30)", tab[35.0] / tab[30.0], ".4f")
r.save(c.out("l_e_ngamma"))
c.publish(Ng30_sp1=sp[1], Ng30_sp8=sp[8], Ng30_fr1=fr[1], Ng30_fr2=fr[2], Ng30_fr4=fr[4], Ng30_fr8=fr[8], Ng30_rich=rich,
          Ng20_fr4=tab[20.0], Ng25_fr4=tab[25.0], Ng30_fr4_tab=tab[30.0], Ng35_fr4=tab[35.0], Ng40_fr4=tab[40.0])
