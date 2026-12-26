"""WE 44-3: finishes selection matrix; the decontamination column is generated
from lesson h-decon through a stated score rule."""
import math

import common as c
import model as m
from homayoun.report import Report

# [start: solve]
D = c.R("decon")
S = c.R("selection")
names, w, sc = D["finishes"], S["weights"], S["scores"]


def rule(df):
    for score, top in ((1, 2), (2, 3), (3, 10), (4, 100)):
        if df < top:
            return score
    return 5


r = Report()
film = D["film_um"]
gen = []
r.line("finish          DF3     rule score  table score")
for i, nm in enumerate(names):
    phi = m.pen_fraction(D["s_um"][i], film)
    df3 = 1 / m.decon_residual(phi, D["r_surface"][i], D["r_pore"][i], 3)
    gen.append(rule(df3))
    r.line(f"{nm:<15} {df3:7.2f}   {rule(df3)}          {sc[i][0]}")
r.kv("rule reproduces the table column", gen == [row[0] for row in sc])
r.line()
tot = m.weighted(sc, w)
r.line("criteria: " + " ".join(S["criteria"]))
r.line("weights:  " + " ".join(f"{x:.2f}" for x in w))
r.line("finish          contributions (w*score)                total")
for i, nm in enumerate(names):
    cont = [x * y for x, y in zip(sc[i], w)]
    cells = " ".join(f"{x:5.2f}" for x in cont)
    r.line(f"{nm:<15} {cells}   {tot[i]:6.3f}")
order = sorted(range(6), key=lambda i: -tot[i])
r.line("order: " + " > ".join(names[i] for i in order[:3]))
gap = tot[order[0]] - tot[order[1]]
r.kv("gap between first and second", gap, ".3f")
r.kv("gap between first and third", tot[order[0]] - tot[order[2]], ".3f")
# one score changed by one point
r.line("one score +-1: does the first place change?")
for crit_i in range(6):
    for dlt in (-1, 1):
        sc2 = [row[:] for row in sc]
        i1 = order[0]
        sc2[i1][crit_i] = min(5, max(1, sc2[i1][crit_i] + dlt))
        t2 = m.weighted(sc2, w)
        if max(range(6), key=lambda i: t2[i]) != i1:
            new = max(range(6), key=lambda i: t2[i])
            r.line(f"  first-place score on {S['criteria'][crit_i]} "
                   f"{dlt:+d}: leader changes to {names[new]}")
# [end: solve]
c.publish(we3_first=tot[order[0]], we3_gap=gap)
r.save(c.out("we3"))
