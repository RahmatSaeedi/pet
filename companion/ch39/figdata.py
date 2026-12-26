"""Plot data for the Chapter 39 figures (diagrams/data/ch39-*.csv)."""
import math
import os
import re

import numpy as np

import chain as ch
import cloud
import common as c
from common import m
from homayoun.report import write_csv

D = "diagrams/data/ch39-"
net = ch.network()
lamA = math.log(2.0) / c.ch32("ar41.half_life")["value"]


def lam(n):
    return float(net.lam[net.index(n)])


# ground chi/Q: stack, ground release
xs = np.geomspace(100.0, 10000.0, 80)
write_csv(D + "chiq.csv", ["x", "stack", "low", "nostack"],
          [[x, ch.chi_q_at("D", x, "vented")[0],
            float(m.chi_q_ground(5.896, 0.0, *ch.sigmas("D", x))), 0.0] for x in xs], ".5g")
write_csv(D + "classes.csv", ["x"] + list("BCDEF"),
          [[x] + [max(ch.chi_q_at(k, x, "vented")[0], 1e-12) for k in "BCDEF"] for x in xs], ".5g")
write_csv(D + "sigz.csv", ["x"] + list("ABCDEF"),
          [[x] + [float(ch.sigmas(k, x)[1]) for k in "ABCDEF"] for x in xs], ".5g")
# vertical profile at 1 km: direct, image, sum (relative)
z = np.linspace(0, 160, 161)
sy, sz = (float(a) for a in ch.sigmas("D", 1000.0))
a, b = np.exp(-0.5 * ((z - 34) / sz) ** 2), np.exp(-0.5 * ((z + 34) / sz) ** 2)
write_csv(D + "profile.csv", ["z", "direct", "image", "sum"], [list(r) for r in zip(z, a, b, a + b)], ".5g")
# decay: network activity relative to shutdown
ts = np.concatenate([[60.0], np.geomspace(3600.0, 60 * 86400.0, 45)])
m22 = c.load(22, "model")
N = m22._ode(net, ch.n_shutdown(), (0.0, float(ts[-1])), ts)
names = ["Kr-88", "I-133", "Xe-133", "I-131", "Cs-137"]
rows = []
for j, t in enumerate(ts):
    rows.append([t / 86400.0] + [max(float(N[net.index(n), j] / ch.n_shutdown()[net.index(n)]), 1e-6) for n in names])
write_csv(D + "decay.csv", ["d"] + [n.replace("-", "") for n in names], rows, ".5g")
# hall: share of the injected activity that has left after t
th = np.linspace(0, 48, 97)
out = []
for t in th:
    row = [t]
    for n in ("I-131", "Kr-88"):
        for v in (1.0, 0.1):
            k = lam(n) * 3600 + v
            row.append(v / k * (1 - math.exp(-k * t)))
    out.append(row)
write_csv(D + "hall.csv", ["h", "Ivent", "Ileak", "Kvent", "Kleak"], out, ".5g")
# argon: share of the atoms vented before decay against the ventilation rate
write_csv(D + "argon.csv", ["v", "share"], [[v, v / (v + lamA * 3600)] for v in np.geomspace(0.02, 20, 80)], ".5g")
# spreading: bell curves at three times, K = 10 m2/s
yy = np.linspace(-60, 60, 121)
sg = [math.sqrt(2 * 10.0 * t) for t in (5.0, 20.0, 45.0)]
write_csv(D + "walk.csv", ["y", "a", "b", "c"],
          [[y] + [math.exp(-0.5 * (y / s) ** 2) / s / math.sqrt(2 * math.pi) for s in sg] for y in yy], ".5g")
# the plume from the side: centre line and one sigma (class D)
write_csv(D + "side.csv", ["x", "up", "low"],
          [[x, 34 + float(ch.sigmas("D", x)[1]), max(34 - float(ch.sigmas("D", x)[1]), 0)] for x in np.linspace(1, 2000, 100)], ".5g")
# cloud dose rate and ground concentration for the Ar-41 release
rows = []
for x in np.geomspace(100.0, 5000.0, 26):
    cq, u, H = ch.chi_q_at("D", float(x), "vented")
    k = cloud.at_energy({E: cloud.kerma_per_release("D", float(x), "vented", E) for E in cloud.ENERGIES}, 1.2836)
    rows.append([x, 38561 * cq, 38561 * cq * 0.3072, 38561 * k * 3600e9])
write_csv(D + "cloud.csv", ["x", "conc", "half", "whole"], rows, ".5g")
# puff at 1 km: concentration in time; plume of 10 min with the same total
t = np.linspace(120, 280, 161)
write_csv(D + "puff.csv", ["t", "c"], [[tt, float(m.puff(1.0, 5.0, tt, 1000.0, 0, 0, 30.0, sy, sy, sz)) * 1e7] for tt in t], ".5g")
# depletion
f = lambda q: ch.sigmas("D", q)[1]
write_csv(D + "deplete.csv", ["x", "I", "Kr88"],
          [[x, m.deposition_depletion(0.005, 5.896, 34.1, f, x), math.exp(-lam("Kr-88") * x / 5.896)] for x in np.linspace(100, 10000, 80)], ".5g")
# rose: annual concentration by sector (mBq/m3) at 500 m
fr = c.reg("wind_rose.sectors")["freq"]
ROSE = 1e3 * float(re.search(r"(?m)^500\s+(\S+)", open(os.path.join(c.EXP, "l_h2_sector.txt"), encoding="utf-8").read()).group(1))
write_csv(D + "rose.csv", ["s", "c"], [[i + 1, ROSE * q / 0.10] for i, q in enumerate(fr)], ".4g")
# lid: vertical profile at two distances, class D, L = 200 m
z = np.linspace(0, 200, 101)
rows = []
for zz in z:
    row = [zz]
    for x in (1000.0, 5000.0, 30000.0):
        s1, s2 = (float(v) for v in ch.sigmas("D", x))
        row.append(float(m.plume_lid(1.0, 5.9, 0.0, zz, 34.0, s1, s2, 200.0, 12)) / m.well_mixed_chi_q(5.9, s1, 200.0))
    rows.append(row)
write_csv(D + "lid.csv", ["z", "a", "b", "c"], rows, ".5g")
# plume rise
F = m.buoyancy_flux(8, 1, 300, 288)
write_csv(D + "rise.csv", ["x", "cool", "warm"],
          [[x, 30 + m.briggs_rise(F, 5.9, x) + 1.07, 30 + m.briggs_rise(m.buoyancy_flux(8, 1, 400, 288), 5.9, x) + 1.07] for x in np.linspace(0, 300, 121)], ".5g")
print("figure data written")
