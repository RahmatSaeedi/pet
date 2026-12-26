"""Lesson c1: the source term as a product of factors.  One nuclide per
group is followed through the chain of the vented path for category RC1."""
import chain as ch
import common as c
from common import Report

net = ch.network()
A1 = ch.activity(3600.0)
share = c.reg("source_term.history")["element_share"]
fr = c.reg("source_term.release_fraction")["RC1"]
df = c.reg("source_term.pool_retention")
conf = c.reg("source_term.confinement")
flt = c.reg("source_term.filter")
v = conf["vent_rate_per_h"] / 3600.0
Q = ch.released_activity("RC1", "vented")
r = Report()
r.line("RC1, vented path: factors from core inventory to the stack (Bq)")
rows = []
for nm in ("Xe-133", "I-131", "Cs-137", "Te-132", "Sr-90"):
    i = net.index(nm)
    g = c.group_of(nm)
    f_hall = v / (net.lam[i] + v)
    rows.append([nm, A1[i], share, fr[g], 1.0 / df[g], f_hall, 1.0 - flt[g], Q[i]])
r.table(["nuclide", "A(1 h)", "elem", "release", "1/DFpool", "hall", "1-eta",
         "Q (Bq)"], rows, ["s", ".3e", ".3f", ".4f", ".4f", ".4f", ".4f", ".3e"])
r.line()
for nm, row in zip(("Xe-133", "I-131", "Cs-137", "Te-132", "Sr-90"), rows):
    prod = row[2] * row[3] * row[4] * row[5] * row[6]
    r.kv(f"{nm} product of factors", prod, ".3e")
    r.kv(f"{nm} fraction of core inventory released", Q[net.index(nm)] / A1[net.index(nm)], ".3e")
c.save(r, "l_c1_chain")
