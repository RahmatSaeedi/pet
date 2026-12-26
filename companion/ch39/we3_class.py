"""WE 39-3 (N): ground-level chi/Q at three distances for classes B-F,
stack release with rise, each class with its own teaching wind."""
import chain as ch
import common as c
from common import Report

r = Report()
X = (300.0, 1000.0, 3000.0)
res = {(k, x): ch.chi_q_at(k, x, "vented") for k in "BCDEF" for x in X}
r.table(["class", "u", "H", "300 m", "1000 m", "3000 m"],
        [[k, res[(k, 300.0)][1], res[(k, 300.0)][2]] + [res[(k, x)][0] for x in X] for k in "BCDEF"],
        ["s", ".2f", ".1f", ".3e", ".3e", ".3e"])
for x in X:
    v = {k: res[(k, x)][0] for k in "BCDEF"}
    r.line("%5.0f m: largest %s, smallest %s, ratio %.3g" % (x, max(v, key=v.get), min(v, key=v.get),
                                                          max(v.values()) / min(v.values())))
r.line("ground release (wake), same distances")
r.table(["class", "300 m", "1000 m", "3000 m"],
        [[k] + [ch.chi_q_at(k, x, "isolated")[0] for x in X] for k in "BCDEF"], ["s", ".3e", ".3e", ".3e"])
c.save(r, "we3_class")
