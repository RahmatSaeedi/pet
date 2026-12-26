"""Lesson d3: chemical form decides the path.  Pool retention changes the
iodine release in proportion and leaves the noble gas untouched; the
thyroid dose (iodines) scales as 1/DF while the cloud-gamma dose (mostly
noble gases) does not.  300 m, class D, RC1, vented path."""
import numpy as np

import chain as ch
import common as c
from common import Report, data

net = ch.network()
Q = ch.released_activity("RC1", "vented")
d = ch.dose_per_nuclide(Q, "D", 300.0, "vented")
r = Report()
r.line("RC1 vented, 300 m, D: split of the two pathways by group")
rows = []
for g in c.GROUPS:
    idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
    rows.append([g, Q[idx].sum(), d["cg_inf"][idx].sum(), d["thy"][idx].sum()])
r.table(["group", "Q (Bq)", "cloud gamma Gy", "thyroid Gy"], rows,
        ["s", ".3e", ".3e", ".3e"])
r.line()
r.line("Sensitivity to the iodine pool retention DF (thyroid scales as 1/DF)")
base = c.reg("source_term.pool_retention")["halogen"]
th0 = d["thy"].sum()
rows = []
for dfv in (1.0, 10.0, 100.0, 1000.0):
    rows.append([dfv, th0 * base / dfv])
r.table(["DF halogen", "thyroid Gy"], rows, ["g", ".3e"])
r.line("cloud gamma does not move: %.3e Gy" % d["cg_inf"].sum())
r.line("chi/Q at 300 m, class D, stack: %.4e s/m3" % d["chi_q"])
c.save(r, "l_d3_chem")
