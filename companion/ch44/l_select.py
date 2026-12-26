"""Lesson h-select: weighted-sum selection matrix, normalisation, and the
stability of the ranking under uncertain weights."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

S = c.R("selection")
D = c.R("decon")
names, w, sc = D["finishes"], S["weights"], [row[:] for row in S["scores"]]
crit = S["criteria"]
r = Report()
# the first criterion is recomputed from lesson h-decon: DF after 3 cycles
film = D["film_um"]
df3 = []
for i, nm in enumerate(names):
    phi = m.pen_fraction(D["s_um"][i], film)
    df3.append(1 / m.decon_residual(phi, D["r_surface"][i], D["r_pore"][i], 3))
r.line("DF after 3 cycles (from lesson h-decon) and the score given in the table:")
for nm, d, row in zip(names, df3, sc):
    r.line(f"  {nm:<14} DF3 {d:7.2f}  score {row[0]}  log10 DF3 {math.log10(d):5.2f}")
r.line()
tot = m.weighted(sc, w)
rank = sorted(range(len(names)), key=lambda i: -tot[i])
r.line("weighted sum (weights " + " ".join(f"{x:.2f}" for x in w) + "):")
for i in rank:
    r.line(f"  {names[i]:<14} {tot[i]:6.3f}")
nm_ = m.minmax_norm(sc)
tot2 = m.weighted(nm_, w)
rank2 = sorted(range(len(names)), key=lambda i: -tot2[i])
r.line("same, after min-max normalisation of every column:")
for i in rank2:
    r.line(f"  {names[i]:<14} {tot2[i]:6.3f}")
r.kv("order unchanged by normalisation", rank == rank2)
r.line()
# remove the worst finish and re-rank (rank reversal check for the weighted sum of raw scores)
keep = [i for i in range(len(names)) if names[i] != "bare_concrete"]
sc3 = [sc[i] for i in keep]
nm3 = m.minmax_norm(sc3)
t3 = m.weighted(nm3, w)
r3 = sorted(range(len(keep)), key=lambda j: -t3[j])
r.line("min-max normalised again after removing bare_concrete:")
for j in r3:
    r.line(f"  {names[keep[j]]:<14} {t3[j]:6.3f}")
r.kv("order among the remaining five unchanged", [keep[j] for j in r3] == [i for i in rank2 if names[i] != "bare_concrete"])
r.line()
# weights uncertain: Dirichlet around the nominal weights
N, seed, scale = S["mc_n"], S["seed"], S["dirichlet_scale"]
rng = random.Random(seed)
alpha = [scale * x for x in w]
win = [0] * len(names)
rank_hist = [[0] * len(names) for _ in names]
for _ in range(N):
    ww = m.dirichlet(rng, alpha)
    t = m.weighted(sc, ww)
    order = sorted(range(len(names)), key=lambda i: -t[i])
    win[order[0]] += 1
    for pos, i in enumerate(order):
        rank_hist[i][pos] += 1
r.line(f"Dirichlet weights, scale {scale:.0f}, {N} draws, seed {seed}: P(first)")
for i in rank:
    p = win[i] / N
    r.line(f"  {names[i]:<14} {p:7.4f}  se {math.sqrt(p * (1 - p) / N):.4f}")
# knock-out constraint: decon score must be >= 3 and cost >= 2
r.line()
ok = [i for i in range(len(names)) if sc[i][0] >= 3 and sc[i][4] >= 2]
r.line("knock-out (decon score >= 3 and cost score >= 2) leaves:")
r.line("   " + ", ".join(names[i] for i in ok))
# weight of decon at which stainless and epoxy tie
i1, i2 = names.index("stainless"), names.index("epoxy")
# vary w_decon, rescale others proportionally
def total_at(wd, i):
    rest = [x for k, x in enumerate(w) if k != 0]
    sr = sum(rest)
    ww = [wd] + [x * (1 - wd) / sr for x in rest]
    return sum(s * x for s, x in zip(sc[i], ww))
lo, hi = 0.0, 1.0
d0 = total_at(0.0, i1) - total_at(0.0, i2)
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if (total_at(mid, i1) - total_at(mid, i2)) * d0 > 0:
        lo = mid
    else:
        hi = mid
r.kv("w_decon at which stainless = epoxy", 0.5 * (lo + hi), ".4f")
c.publish(select_top=tot[rank[0]], select_p_first_stainless=win[i1] / N, select_mc_n=N)
r.save(c.out("l_select"))
