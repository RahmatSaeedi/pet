"""Lesson d5: filtration and the stack.  DF = 1/(1-eta); vented path total
by group; sensitivity of the vented iodine release to the filter efficiency."""
import chain as ch
import common as c
from common import Report

flt = c.reg("source_term.filter")
net = ch.network()
r = Report()
r.line("Filter efficiency and decontamination factor DF = 1/(1-eta)")
rows = []
for g in c.GROUPS:
    e = flt[g]
    rows.append([g, e, 1.0 / (1.0 - e)])
r.table(["group", "eta", "DF"], rows, ["s", ".4f", ".4g"])
r.line()
Q = ch.released_activity("RC1", "vented")
i = net.index("I-131")
base = Q[i]
r.line("I-131 released by the vented path against the iodine filter efficiency")
rows = []
for e in (0.0, 0.90, 0.95, 0.99, 0.999):
    rows.append([e, base * (1.0 - e) / (1.0 - flt["halogen"])])
r.table(["eta", "I-131 Bq"], rows, ["g", ".4e"])
r.line("efficiency 0.95 -> 0.90 doubles the release: %.3f" % (base * 0.10 / 0.05 / base))
c.save(r, "l_d5_filter")
