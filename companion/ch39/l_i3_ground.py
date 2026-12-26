"""Lesson i3: ground shine and the milk pathway, for the RC1 vented release
at 300 m, class D: deposit, 24 h ground-shine kerma, and the child's
thyroid dose through milk."""
import math

import numpy as np

import chain as ch
import cloud
import common as c
from common import Report, m

net = ch.network()
Q = ch.released_activity("RC1", "vented")
g, dep = ch.ground_dose(Q, "D", 300.0, "vented")
d = ch.dose_per_nuclide(Q, "D", 300.0, "vented")
r = Report()
r.line("RC1 vented, class D, 300 m: deposition and ground shine (24 h stay)")
rows = []
order = sorted(range(len(net.names)), key=lambda i: -g[i])[:8]
for i in order:
    rows.append([net.names[i], c.group_of(net.names[i]), dep[i], g[i], g[i] / g.sum()])
r.table(["nuclide", "group", "deposit Bq/m2", "kerma Gy", "share"], rows,
        ["s", "s", ".3e", ".3e", ".4f"])
r.kv("ground shine total", g.sum(), ".4e", "Gy")
gp = c.reg("dose_model.ground")
r.kv("same without shielding and roughness factors",
     g.sum() / (gp["shielding_factor"] * gp["roughness_factor"]), ".4e", "Gy")
for E in (0.5, 1.0):        # scattered photons, with the buildup of the cloud lesson
    x = np.geomspace(c.mu_air(E) * gp["detector_height_m"], 40.0, 20001)
    un = np.trapezoid(np.exp(-x), np.log(x))
    r.kv(f"with buildup / uncollided, {E} MeV",
         np.trapezoid(cloud.B(E, x) * np.exp(-x), np.log(x)) / un, ".3f")
r.kv("cloud gamma total (semi-infinite)", d["cg_inf"].sum(), ".4e", "Gy")
r.kv("cloud gamma total (whole plume)", d["cg_fin"].sum(), ".4e", "Gy")
r.line()
i131 = net.index("I-131")
dth, intake = ch.milk_thyroid(dep[i131])
r.kv("I-131 deposit", dep[i131], ".4f", "Bq/m2")
r.kv("child intake via milk", intake, ".4f", "Bq")
r.kv("child thyroid dose via milk", dth, ".4e", "Gy")
r.kv("adult inhalation thyroid dose (I-131 + others)", d["thy"].sum(), ".4e", "Gy")
r.kv("milk / inhalation", dth / d["thy"].sum(), ".3f")
c.save(r, "l_i3_ground")
