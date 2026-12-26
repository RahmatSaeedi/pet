"""Lesson f-cutsets: MOCUS by hand, Boolean absorption, and the minimal cut
sets of the small tree, of the shutdown tree and of the heat-removal tree.
Writes the generated fragments of the cut-set tables."""
import common as c
import model as m
from homayoun.report import Report


def _show(work):
    return " | ".join(sorted(".".join(sorted(s)) for s in work))


# [start: trace]
def mocus_trace(tree, top):
    """MOCUS, printing the working list after every expansion."""
    work, step, lines = [frozenset([top])], 0, []
    lines.append(f"{step}: " + _show(work))
    while any(x in tree for s in work for x in s):
        new = []
        for cs in work:
            g = next((x for x in sorted(cs) if x in tree), None)
            if g is None:
                new.append(cs)
                continue
            rest, (op, kids) = cs - {g}, tree[g]
            new += ([rest | frozenset(kids)] if op == "AND"
                    else [rest | {k} for k in kids])
        work = list({s for s in new})
        step += 1
        lines.append(f"{step}: " + _show(work))
    return lines, work
# [end: trace]


r = Report()
lines, raw = mocus_trace(c.SMALL_TREE, "TOP")
for ln in lines:
    r.line(ln if len(ln) <= 78 else ln[:75] + "...")
r.line()
r.kv("sets after expansion", len(raw))
r.kv("absorption: {PA,PB} and {PA,PB,VA} leave", len(m._absorb([frozenset({"PA", "PB"}), frozenset({"PA", "PB", "VA"})])), "", "set")
mcs = m.mocus(c.SMALL_TREE, "TOP")
r.kv("minimal cut sets", len(mcs))
p = c.small_p()
r.line()
r.table(["cut set", "order", "probability"],
        [[" . ".join(sorted(s)), len(s), m.p_cut(s, p)] for s in mcs],
        ["s", ".0f", ".3e"])
r.line()
sd = m.mocus(c.SD_TREE, "SD_FAIL")
dl = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP)
dn = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_NOLOOP)
r.kv("shutdown tree: basic events", len(m.events(c.SD_TREE, "SD_FAIL")))
r.kv("shutdown tree: minimal cut sets", len(sd))
_nev = len(m.events(c.DHR_TREE, "DHR_FAIL"))
r.kv("heat-removal tree: basic events + house event", f"{_nev - 1} + 1")
r.kv("heat removal, loss of power state: cut sets", len(dl))
r.kv("heat removal, power available state: cut sets", len(dn))
r.kv("order histogram, shutdown", str(sorted([len(s) for s in sd])))
r.kv("order histogram, heat removal (LOOP)", str(sorted([len(s) for s in dl])))
r.save(c.out("l_cutsets"))
