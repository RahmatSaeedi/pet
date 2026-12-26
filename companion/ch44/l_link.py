"""Lesson c-link: link table, layout cost, every arrangement, heuristics."""
import math

import common as c
import model as m
from homayoun.report import Report

L = c.R("link_table")
names = L["elements"]
w = m.link_weights(L["freq"], L["importance"])
xs, ys = L["slot_x_m"], L["slot_y_m"]
asb = L["as_built"]
n = len(names)
r = Report()
r.line("link weight w_ij = frequency x importance (upper triangle):")
r.line("        " + " ".join(f"{x:>6}" for x in names))
for i in range(n):
    r.line(f"{names[i]:<7} " + " ".join(f"{(w[i][j] if j > i else 0):6d}" for j in range(n)))
tot = sum(w[i][j] for i in range(n) for j in range(i + 1, n))
r.kv("sum of all pair weights", tot)
strength = [sum(w[i]) for i in range(n)]
r.line("element strength (row sum): " + ", ".join(f"{names[i]} {strength[i]}" for i in range(3)))
r.line("                          " + ", ".join(f"{names[i]} {strength[i]}" for i in range(3, n)))
r.line()
dbar = m.mean_pair_distance(xs, ys)
r.kv("mean slot-pair distance", dbar, ".4f", "m")
r.kv("expected cost, random layout (sum w x dbar)", tot * dbar, ".2f")
costs = m.all_costs(w, xs, ys)
vals = [x[0] for x in costs]
mean_all = sum(vals) / len(vals)
r.kv("number of arrangements", len(vals))
r.kv("mean over all 720 (exact)", mean_all, ".2f")
best = min(costs)
worst = max(costs)
r.kv("best cost", best[0], ".2f")
r.kv("worst cost", worst[0], ".2f")
r.kv("as built cost", m.layout_cost(w, xs, ys, asb), ".2f")
r.kv("best / mean", best[0] / mean_all, ".4f")
r.kv("as built / best", m.layout_cost(w, xs, ys, asb) / best[0], ".4f")
r.line("best arrangement, slot of each element:")
r.line("   " + " ".join(f"{names[i]}->{best[1][i]}" for i in range(n)))
# slot 2 and 3 are the two nearest the operator: window fixed in the middle
fixed = {0: 2}
cf = m.all_costs(w, xs, ys, fixed=fixed)
bf = min(cf)
r.kv("best with window fixed at slot 2", bf[0], ".2f")
r.kv("count of arrangements with window at slot 2", len(cf))
r.line("   -> " + " ".join(f"{names[i]}->{bf[1][i]}" for i in range(n)))
srt = sorted(vals)
r.kv("share of arrangements within 5 % of best", sum(1 for v in vals if v <= 1.05 * best[0]) / len(vals), ".4f")
r.kv("median cost", srt[len(srt) // 2], ".2f")
# swap descent from the as-built layout
pp, cc, steps = m.swap_descent(w, xs, ys, asb)
r.line()
r.kv("swap descent from as built: final cost", cc, ".2f")
r.kv("swaps made", steps)
r.kv("reached the global optimum", "yes" if abs(cc - best[0]) < 1e-9 else "no")
# mirror pairs
mir = [5 - s for s in best[1]]
r.kv("mirror image of best has equal cost", abs(m.layout_cost(w, xs, ys, mir) - best[0]) < 1e-9)
# the three-link taxonomy: top five links
pairs = sorted(((w[i][j], names[i], names[j]) for i in range(n) for j in range(i + 1, n)), reverse=True)
r.line()
r.line("five heaviest links:")
for x, a, b in pairs[:5]:
    r.line(f"   {a}-{b}: {x}")
r.kv("their share of the total weight", sum(p[0] for p in pairs[:5]) / tot, ".4f")
c.publish(link_best=best[0], link_mean=mean_all, link_asbuilt=m.layout_cost(w, xs, ys, asb),
          link_expected_formula=tot * dbar, link_worst=worst[0])
r.save(c.out("l_link"))
