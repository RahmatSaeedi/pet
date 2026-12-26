"""WE 38-3 (E): importance measures of the small tree by hand and program."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
p = c.small_p()
mcs = m.mocus(c.SMALL_TREE, "TOP")
# [start: imp]
base, imp = m.importance(mcs, p)
# [end: imp]
r.kv("P(TOP) exact", base, ".5e")
r.line()
rows = []
for e in ("CCF", "ELEC", "PA", "VA"):
    v = imp[e]
    rows.append([e, v["P"], v["B"], v["FV"], v["RAW"], v["RRW"], v["CR"]])
r.table(["event", "p", "Birnbaum", "FV", "RAW", "RRW", "criticality"], rows,
        ["s", ".2e", ".3e", ".4f", ".3g", ".4f", ".4f"])
r.line()
r.line("hand route for PA: cut sets containing PA are {PA,PB} and {PA,VB}")
fv_h = (m.p_cut(frozenset({"PA", "PB"}), p) + m.p_cut(frozenset({"PA", "VB"}), p)) / m.rare_event(mcs, p)
r.kv("FV(PA), rare-event cut-set form", fv_h, ".4f")
r.kv("FV(PA), exact", imp["PA"]["FV"], ".4f")
r.kv("Birnbaum(PA) ~ P(PB) + P(VB)", p["PB"] + p["VB"], ".4e")
r.kv("Birnbaum(PA), exact", imp["PA"]["B"], ".4e")
r.line()
r.line("rankings by measure (equal-probability events form ties, shown with =)")
for key in ("FV", "RAW", "B"):
    order = sorted(imp, key=lambda e: (-round(imp[e][key], 9), e))
    txt = order[0]
    for a, b in zip(order, order[1:]):
        txt += (" = " if abs(imp[a][key] - imp[b][key]) < 1e-9 * abs(imp[a][key]) + 1e-12 else " > ") + b
    r.kv(f"order by {key}", txt)
r.save(c.out("we3"))
