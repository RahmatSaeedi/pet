"""Lesson i4: pathways side by side for the two categories and two paths at
300 m, class D, and the capture caveat (Xe-135) bounded by its share."""
import numpy as np

import chain as ch
import common as c
from common import Report, data

net = ch.network()
r = Report()
r.line("Pathway doses at 300 m, class D (Gy; teaching, not design values)")
rows = []
for cat in ("RC1", "RC2"):
    for path in ("vented", "isolated"):
        Q = ch.released_activity(cat, path)
        d = ch.dose_per_nuclide(Q, "D", 300.0, path)
        gd, dep = ch.ground_dose(Q, "D", 300.0, path)
        rows.append([f"{cat} {path}", d["cg_fin"].sum(), d["cg_inf"].sum(), d["thy"].sum(),
                     ch.effective_inhalation(d), gd.sum()])
r.table(["case", "cloud", "half space", "thyroid inh", "eff inh Sv", "ground 24 h"],
        rows, ["s"] + [".3e"] * 5)
r.line()
Q = ch.released_activity("RC1", "vented")
d = ch.dose_per_nuclide(Q, "D", 300.0, "vented")
tot = d["cg_inf"].sum()
order = np.argsort(d["cg_inf"])[::-1][:6]
r.line("cloud gamma, RC1 vented: largest nuclides")
rows = [[net.names[i], d["cg_inf"][i], d["cg_inf"][i] / tot] for i in order]
r.table(["nuclide", "Gy", "share"], rows, ["s", ".3e", ".4f"])
ix = net.index("Xe-135")
r.kv("Xe-135 share of the cloud-gamma sum", d["cg_inf"][ix] / tot, ".4f")
r.line("the network has no neutron capture, so its Xe-135 is an upper bound;")
r.line("the whole cloud-gamma sum cannot be over-stated by more than this share")
w = data.reg("icrp103.w_T")
r.kv("w_T thyroid (Chapter 35 register)", w["thyroid"], ".2f")
r.kv("thyroid contribution to effective dose (floor)", d["thy"].sum() * w["thyroid"], ".3e", "Sv")
c.save(r, "l_i4_total")
