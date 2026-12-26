"""WE 45-1: frequency, period and spectral response of a single-degree-of-freedom item."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
_I = c.R("we_item")
mass, k = _I["mass_kg"], _I["k_N_m"]
# [start: solve]
w = math.sqrt(k / mass)
f, T = w / 2 / math.pi, 2 * math.pi / w
r = Report()
r.kv("omega = sqrt(k/m)", w, ".4f", "rad/s")
r.kv("f", f, ".4f", "Hz")
r.kv("T", T, ".5f", "s")
res = {}
for z in (0.02, 0.05, 0.10):
    sd, sv, sab = m.sdof_peaks(a, dt, w, z)
    res[z] = (sd, w * sd, w * w * sd, sab)
    r.line(f"zeta {z:4.2f}: Sd {sd*1000:8.4f} mm  Sv {w*sd:7.4f} m/s"
           f"  Sa {w*w*sd/G:7.4f} g  abs {sab/G:7.4f} g")
sd5, _, sa5, ab5 = res[0.05]
r.kv("equivalent static force m Sa (5 percent)", mass * sa5 / 1e3, ".3f", "kN")
r.kv("weight m g", mass * G / 1e3, ".3f", "kN")
r.kv("force / weight", sa5 / G, ".4f")
r.kv("stress-free check: k Sd", k * sd5 / 1e3, ".3f", "kN")
r.kv("rigid-body force m PGA", mass * c.PGA_G * G / 1e3, ".3f", "kN")
r.kv("amplification Sa / PGA", sa5 / G / c.PGA_G, ".4f")
r.kv("zeta 0.02 over zeta 0.10", res[0.02][2] / res[0.10][2], ".4f")
# [end: solve]
r.save(c.out("we1"))
c.publish(we1_f=f, we1_sa5=sa5 / G, we1_force=mass * sa5 / 1e3, we1_sd=sd5 * 1000, we1_sa2=res[0.02][2] / G, we1_sa10=res[0.10][2] / G,
          we1_kSd=k * sd5 / 1e3, we1_amp=sa5 / G / c.PGA_G)
