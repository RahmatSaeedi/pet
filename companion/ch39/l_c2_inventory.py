"""Lesson c2: which nuclides matter.  Key nuclides of the Chapter 22 network
at shutdown and one hour later, by group, with decay constant."""
import numpy as np

import common as c
import chain as ch
from common import Report

net = ch.network()
A0 = ch.activity(0.0)
A1 = ch.activity(3600.0)
r = Report()
r.line("Key nuclides, 10 MW HRR core, 7 cycles (Bq)")
rows = []
for nm in c.KEY:
    i = net.index(nm)
    rows.append([nm, c.group_of(nm), c.hl_text(net.lam[i]), A0[i], A1[i],
                 float(net.e_em[i])])
r.table(["nuclide", "group", "half-life", "A(0)", "A(1 h)", "E_gam MeV"], rows,
        ["s", "s", "s", ".3e", ".3e", ".3f"])
r.line()
tot0, tot1 = A0.sum(), A1.sum()
r.kv("all nuclides, shutdown", tot0, ".3e", "Bq")
r.kv("all nuclides, 1 h", tot1, ".3e", "Bq")
r.kv("ratio 1 h / shutdown", tot1 / tot0, ".4f")
r.line()
r.line("group sums at 1 h and share of the 1 h total")
rows = []
for g in c.GROUPS:
    idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
    rows.append([g, A1[idx].sum(), A1[idx].sum() / tot1])
r.table(["group", "A(1 h) Bq", "share"], rows, ["s", ".3e", ".4f"])
c.save(r, "l_c2_inventory")

# ---- saturation yield, and which nuclides carry the photon power -------
r2 = Report()
m22 = c.load(22, "model")
F = c.c22().fission_rate()
Ns = m22.steady_inventory(net, c.c22().mix_hrr(), F)
Asat = net.lam * Ns
r2.line("Cumulative yield y = A_sat/F and the 7-cycle fraction of saturation")
rows = []
for nm in ("Xe-133", "I-131", "I-133", "Cs-137", "Sr-90"):
    i = net.index(nm)
    rows.append([nm, Asat[i] / F, A0[i] / Asat[i]])
r2.table(["nuclide", "y per fission", "A(0)/A_sat"], rows, ["s", ".5f", ".4f"])
cy = c.c22().cycle()
le = net.lam[net.index("I-131")] * 86400
one, per = 1 - np.exp(-le * cy["fpd"]), 1 - np.exp(-le * (cy["fpd"] + cy["outage_d"]))
r2.kv("I-131, one cycle; repeated cycles", f"{one:.4f}; {one / per:.4f}")
r2.kv("sum of y over all nuclides (A_sat/F)", Asat.sum() / F, ".2f", "decays/fission")
r2.line()
P = A1 * net.e_em                                # photon power MeV/s at 1 h
r2.line("Photon power at 1 h: total %.3e MeV/s; largest nuclides" % P.sum())
order = np.argsort(P)[::-1][:8]
rows = [[net.names[i], c.group_of(net.names[i]), P[i], P[i] / P.sum()] for i in order]
r2.table(["nuclide", "group", "MeV/s", "share"], rows, ["s", "s", ".3e", ".4f"])
r2.line()
r2.line("Photon power by group at 1 h")
rows = []
for g in c.GROUPS:
    idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
    rows.append([g, P[idx].sum(), P[idx].sum() / P.sum()])
r2.table(["group", "MeV/s", "share"], rows, ["s", ".3e", ".4f"])
c.save(r2, "l_c2_yield")
