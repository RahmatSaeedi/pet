"""WE 44-1: task and link analysis for a generic hot-cell workstation: the
pair-by-pair layout cost of the as-built and the best arrangement."""
import math

import common as c
import model as m
from homayoun.report import Report

# [start: solve]
L = c.R("link_table")
names = L["elements"]
w = m.link_weights(L["freq"], L["importance"])
xs, ys = L["slot_x_m"], L["slot_y_m"]
asb = L["as_built"]
costs = m.all_costs(w, xs, ys)
best = min(costs)[1]
r = Report()

def slot(k):
    return f"{k}:({xs[k]:+.2f},{ys[k]:.2f})"


def dist(perm, i, j):
    return math.hypot(xs[perm[i]] - xs[perm[j]], ys[perm[i]] - ys[perm[j]])


r.line("slots: " + " ".join(slot(k) for k in range(3)))
r.line("       " + " ".join(slot(k) for k in range(3, 6)))
tot = {}
for label, perm in (("as built", asb), ("best", best)):
    r.line()
    at = [f"{names[i]} {perm[i]}" for i in range(6)]
    r.line(f"{label}: slot of " + ", ".join(at[:3]))
    r.line("          " + ", ".join(at[3:]))
    r.line("pair            w    d m    w*d")
    s = 0.0
    rows = []
    for i in range(6):
        for j in range(i + 1, 6):
            if w[i][j] == 0:
                continue
            d = dist(perm, i, j)
            rows.append((w[i][j] * d, names[i], names[j], w[i][j], d))
            s += w[i][j] * d
    for wd, a, b, ww, d in sorted(rows, reverse=True)[:6]:
        r.line(f"{a + '-' + b:<14} {ww:4d}  {d:5.3f}  {wd:7.2f}")
    r.kv("total cost (all pairs)", s, ".2f")
    tot[label] = s
r.line()
r.kv("as built / best", tot["as built"] / tot["best"], ".4f")
r.kv("saving", 1 - tot["best"] / tot["as built"], ".4f")
# hand-sized check: the two heaviest links alone
d_am = dist(asb, 0, 1)
d_bm = dist(best, 0, 1)
r.kv("window-manip distance as built", d_am, ".4f", "m")
r.kv("window-manip distance best", d_bm, ".4f", "m")
saved = tot["as built"] - tot["best"]
r.kv("their share of the total saving", 150 * (d_am - d_bm) / saved, ".4f")
r.line()
r.line("sensitivity: scale the window-manip weight (150) by f; best layout")
r.line("and the extra cost of keeping the f=1 best layout when the weight")
r.line("is really f*150")
for f in (0.5, 0.8, 1.2, 2.0):
    w2 = [row[:] for row in w]
    w2[0][1] = w2[1][0] = w[0][1] * f
    cs = all_costs_ = m.all_costs(w2, xs, ys)
    b2 = min(cs)
    keep = m.layout_cost(w2, xs, ys, best)
    r.line(f"  f {f:3.1f}: best {b2[0]:7.2f} same layout {b2[1] == best!s:<5}"
           f" f=1 layout {keep:7.2f} regret {keep / b2[0] - 1:6.4f}")
# [end: solve]
c.publish(we1_asbuilt=tot["as built"], we1_best=tot["best"])
r.save(c.out("we1"))
