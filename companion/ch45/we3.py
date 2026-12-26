"""WE 45-3: in-structure amplification: floor acceleration and a flexible item on floor 2."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

t, a, dt = c.motion()
G = c.G
M, K = c.bldg3()
w, ph = m.modes(M, K)
Gam, _ = m.participation(M, ph)
# [start: solve]
fa = np.load(c.CACHE + "/_fa.npy")
sa = np.array([wi * wi * m.sdof_peaks(a, dt, wi, 0.05)[0] for wi in w])
r = Report()
A = np.zeros((3, 3))
for j in range(3):
    for i in range(3):
        A[j, i] = Gam[i] * ph[j, i] * sa[i]
r.line("modal floor accelerations Gamma_i phi_ji Sa_i (g)")
for j in range(3):
    srss_j = math.sqrt(np.sum(A[j] ** 2)) / G
    hist_j = np.max(np.abs(fa[j])) / G
    r.line(f"floor {j+1}: " + " ".join(f"{A[j,i]/G:8.4f}" for i in range(3))
           + f"   SRSS {srss_j:7.4f}   history {hist_j:7.4f}")
r.line()
fe, ze = 8.0, 0.03
j = 1
fi = w / 2 / math.pi
Tr = [m.transmissibility(fi[i] / fe, ze) for i in range(3)]
apx = math.sqrt(sum((abs(A[j, i]) * Tr[i]) ** 2 for i in range(3)))
zpa = math.sqrt(np.sum(A[j] ** 2))
th = m.sdof_peaks(fa[j], dt, 2 * math.pi * fe, ze)[2]
r.line("item at 8 Hz, zeta 0.03, on floor 2")
for i in range(3):
    r.line(f"  mode {i+1}: f {fi[i]:7.3f} Hz  r = {fi[i]/fe:6.3f}"
           f"  T(r) = {Tr[i]:7.3f}"
           f"  term {abs(A[j,i])*Tr[i]/G:7.4f} g")
r.kv("approximate floor-spectrum value", apx / G, ".4f", "g")
r.kv("time-history value", th / G, ".4f", "g")
r.kv("approximate / history", apx / th, ".4f")
r.kv("amplification over ground PGA, history", th / G / c.PGA_G, ".4f")
r.kv("amplification over floor-2 ZPA, history",
     th / np.max(np.abs(fa[j])), ".4f")
# [end: solve]
r.save(c.out("we3"))
c.publish(we3_zpa2_srss=zpa / G, we3_zpa2_th=float(np.max(np.abs(fa[j]))) / G, we3_apx=apx / G, we3_th=th / G, we3_ratio=apx / th, we3_amp=th / G / c.PGA_G,
          we3_zpa3_srss=math.sqrt(np.sum(A[2] ** 2)) / G, we3_zpa3_th=float(np.max(np.abs(fa[2]))) / G)
