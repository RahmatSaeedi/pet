"""Lesson c-power: real, reactive and apparent power; power factor correction."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
# [start: solve]
P1, pf1, pf2 = 100.0, 0.80, 0.95          # kW, before, after
Q1 = P1 * math.tan(math.acos(pf1))
S1 = P1 / pf1
Qc = m.pf_correction_kvar(P1, pf1, pf2)
Q2 = Q1 - Qc
S2 = P1 / pf2
# [end: solve]
r.kv("Q before", Q1, ".2f", "kvar")
r.kv("S before", S1, ".2f", "kVA")
r.kv("capacitor Q_c", Qc, ".2f", "kvar")
r.kv("Q after", Q2, ".2f", "kvar")
r.kv("S after", S2, ".2f", "kVA")
r.kv("current after / before", S2 / S1, ".4f")
r.line()
# average of p(t) over one cycle, numerically, for phi = 36.87 deg
phi = math.acos(pf1)
th = (np.arange(20000) + 0.5) * 2 * math.pi / 20000
Vm, Im = 1.0, 1.0
p = Vm * np.cos(th) * Im * np.cos(th - phi)
r.kv("mean p / (Vm Im / 2)", p.mean() / (Vm * Im / 2), ".5f")
r.kv("cos phi", math.cos(phi), ".5f")
q = Vm * np.sin(th) * Im * np.cos(th - phi) * 0 + (Vm * Im / 2) * math.sin(phi) * np.sin(2 * th)
r.kv("max of Q-term / (Vm Im / 2)", q.max() / (Vm * Im / 2), ".5f")
r.kv("sin phi", math.sin(phi), ".5f")
r.save(c.out("l_power"))
