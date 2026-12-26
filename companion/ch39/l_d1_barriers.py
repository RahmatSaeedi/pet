"""Lesson d1: barrier factors per chemical group on the two paths."""
import chain as ch
import common as c
from common import Report

fr = c.reg("source_term.release_fraction")
df = c.reg("source_term.pool_retention")
flt = c.reg("source_term.filter")
conf = c.reg("source_term.confinement")
vent = conf["vent_rate_per_h"]
leak = conf["isolated_leak_per_h"]
r = Report()
r.line("Teaching factors per group (all (c), none read from a document)")
rows = []
for g in c.GROUPS:
    rows.append([g, fr["RC1"][g], fr["RC2"][g], df[g], flt[g]])
r.table(["group", "f(RC1)", "f(RC2)", "DF pool", "eta filter"], rows,
        ["s", ".4g", ".4g", ".4g", ".4g"])
r.line()
r.line("Release fraction of the INVENTORY AT THE FUEL after all barriers")
r.line("(stable-nuclide limit: hall factor v/(lam+v) -> 1)")
rows = []
for g in c.GROUPS:
    for cat in ("RC1", "RC2"):
        share = c.reg("source_term.history")["element_share"]
        vented = share * fr[cat][g] / df[g] * (1 - flt[g])
        isol = share * fr[cat][g] / df[g]
        rows.append([f"{g} {cat}", vented, isol, isol / vented if vented > 0 else float("nan")])
r.table(["group, category", "vented", "isolated", "isolated/vented"], rows,
        ["s", ".3e", ".3e", ".4g"])
r.line()
r.line("In the isolated path the leak is %.2f /h against %.2f /h vented" % (leak, vent))
c.save(r, "l_d1_barriers")
