"""Lesson j-neutrons, figure: energies of the 18O(p,n)18F neutrons of a target
that stops the beam, next to the fission spectrum. Two assumptions: every
reaction leaves F-18 in its ground state, and the neutron leaves evenly in all
directions of the centre-of-mass frame (its laboratory energy is then uniform
between the two extremes). Excited states would move neutrons to lower energy."""
import math
import os

import numpy as np

import common as c
from homayoun.report import ROOT

h = c.load(32, "l_h_cyc")
r = c.Report()
g = np.linspace(0.0, 16.0, 321)
dg = g[1] - g[0]
f = np.zeros_like(g)
w = np.array(h.w)
w = w / w.sum()
for wi, Ep in zip(w, h.Es):
    Tn = (Ep * 18.0 / 19.0 + h.Q) * 18.0 / 19.0        # neutron energy in the c.m. frame
    if Tn <= 0 or wi == 0:
        continue
    a, b = math.sqrt(Tn), math.sqrt(Ep) / 19.0          # speeds, in units of sqrt(MeV)
    lo, hi = (a - b) ** 2, (a + b) ** 2
    ov = np.clip(np.minimum(g + dg / 2, hi) - np.maximum(g - dg / 2, lo), 0, None)
    f += wi * ov / (hi - lo) / dg
E, chi = c.pfns()
r.kv("integral of the curve", float(np.trapezoid(f, g)), ".4f")
r.kv("mean energy from the curve", float(np.trapezoid(f * g, g)), ".2f", "MeV")
ch = np.interp(g, E, chi, right=0.0)
for cut in (5.0, 10.0):
    k = g >= cut
    r.kv(f"share above {cut:g} MeV, cyclotron", float(np.trapezoid(f[k], g[k])), ".3f")
    r.kv(f"share above {cut:g} MeV, fission", float(np.trapezoid(ch[k], g[k])), ".5f")
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-nspec.csv"), np.column_stack([g, f, ch]),
           delimiter=",", header="E,cyc,chi", comments="", fmt="%.6g")
r.save(c.out("l_h3_nspec"))
