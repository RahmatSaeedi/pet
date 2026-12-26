"""Lesson d2: released activity by group for RC1 and RC2 on both paths, and
the ratios between categories (activity, not dose)."""
import chain as ch
import common as c
from common import Report

net = ch.network()
r = Report()
r.line("Activity released to the atmosphere by group (Bq)")
rows = []
res = {}
for path in ("vented", "isolated"):
    for cat in ("RC1", "RC2"):
        Q = ch.released_activity(cat, path)
        res[(cat, path)] = Q
        rows.append([f"{cat} {path}"] + [Q[[i for i, n in enumerate(net.names)
                                          if c.group_of(n) == g]].sum() for g in c.GROUPS])
r.table(["case"] + list(c.GROUPS), rows, ["s"] + [".3e"] * 5)
r.line()
r.line("RC2 / RC1, vented path, by group")
rows = []
for g in c.GROUPS:
    idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
    rows.append([g, res[("RC2", "vented")][idx].sum() / res[("RC1", "vented")][idx].sum()])
r.table(["group", "ratio"], rows, ["s", ".4g"])
r.line()
for nm in ("Xe-133", "I-131", "Cs-137"):
    i = net.index(nm)
    r.kv(f"{nm} RC1 vented / RC1 isolated", res[("RC1", "vented")][i] / res[("RC1", "isolated")][i], ".4g")
c.save(r, "l_d2_fractions")
