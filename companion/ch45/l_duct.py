"""Lesson e-ductility: elastic-perfectly-plastic spectra against two rules."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
D = c.R("ductility")
r = Report()
chk = []
r.line("elastic check: central difference, yield force never reached")
for T in D["periods_s"]:
    w = 2 * math.pi / T
    sd = m.sdof_peaks(a, dt, w, D["zeta"])[0]
    ue, _ = m.ep_peak(a, dt, w, D["zeta"], 1.0e9)
    chk.append((ue - sd) / sd)
    r.line(f"  T = {T:4.2f} s: exact {sd*1000:9.5f} mm  c.diff {ue*1000:9.5f} mm  rel {(ue-sd)/sd:+.1e}")
r.line()
r.line("yield force fy/m = Sa / R.   mu = peak u / uy,  ratio = peak u / elastic Sd")
r.line("  T s   R   fy/m g   mu     u/Sd   mu=R rule  (R^2+1)/2 rule")
out = {}
for T in D["periods_s"]:
    w = 2 * math.pi / T
    sd = m.sdof_peaks(a, dt, w, D["zeta"])[0]
    sa = w * w * sd
    for R in D["R_values"]:
        um, mu = m.ep_peak(a, dt, w, D["zeta"], sa / R)
        out[(T, R)] = (mu, um / sd)
        r.line(f"{T:5.2f} {R:3.0f} {sa/R/G:8.4f} {mu:7.3f} {um/sd:7.3f} {R:8.1f} {(R*R+1)/2:12.2f}")
r.line()
r.kv("PGA for comparison", c.PGA_G, ".4f", "g")
r.line("equivalent damping of a loop cycled to mu: z = 2 (mu - 1) / (pi mu)")
for mu in (1.5, 2.0, 4.0):
    r.line(f"  mu = {mu:3.1f}: zeta_eq = {m.eqz_ep(mu):.4f}")
r.save(c.out("l_duct"))
c.publish(duct_chk_01=chk[0], duct_chk_03=chk[1], duct_chk_10=chk[2], duct_mu_03_4=out[(0.3, 4.0)][0], duct_mu_03_2=out[(0.3, 2.0)][0], duct_mu_01_2=out[(0.1, 2.0)][0],
          duct_mu_10_4=out[(1.0, 4.0)][0], duct_ratio_10_4=out[(1.0, 4.0)][1], duct_mu_03_1=out[(0.3, 1.0)][0],
          duct_mu_10_2=out[(1.0, 2.0)][0], duct_mu_10_6=out[(1.0, 6.0)][0])
