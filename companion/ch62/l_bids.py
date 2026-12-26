r"""Lessons e-score, e-sens, e-tco and e-make: bid scoring, the fragility of a ranking, total cost of
ownership and make against buy (A-1227, A-1228, A-1229, A-1235).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_bids.py"""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
BD, WI = c.BD, c.WI
NAMES = BD["names"]
W = BD["weights"]


def criteria(price, tech, deliv, rec, rule="ratio", ref=100.0):
    if rule == "ratio":
        ps = m.score_price_ratio(price)
    elif rule == "minmax":
        ps = m.score_price_minmax(price)
    else:
        ps = m.score_price_ref(price, ref)
    return [ps, list(tech), m.score_min_better(deliv), list(rec)]


def totals(price, tech, deliv, rec, w, rule="ratio"):
    return m.weighted(criteria(price, tech, deliv, rec, rule), w)


def annual(i):
    return BD["opex_per_year"][i] + BD["spares_per_year"][i] + BD["downtime_h_per_year"][i] * BD["downtime_cu_per_h"]


# ---------------------------------------------------------------------- e-score
r = Report()
r.line("Four bids, three price-scoring rules, weights %s (A-1227)" % W)
r.table(["bid", "price", "technical", "delivery d", "record"],
        [[NAMES[i], BD["price"][i], BD["technical"][i], BD["delivery_days"][i], BD["record"][i]]
         for i in range(4)], ["", ".0f", ".0f", ".0f", ".0f"])
r.line()
# [start: rules]
P, T_, D_, R_ = BD["price"], BD["technical"], BD["delivery_days"], BD["record"]
res = {}
for rule in ("ratio", "minmax", "ref"):
    S = criteria(P, T_, D_, R_, rule)
    res[rule] = (S, m.weighted(S, W))
# [end: rules]
for rule, label in (("ratio", "price score = 100 Pmin / P"),
                    ("minmax", "price score = 100 (Pmax - P)/(Pmax - Pmin)"),
                    ("ref", "price score = 100 (1 - (P - 100)/50)")):
    S, V = res[rule]
    r.line(f"Rule {rule}: {label}")
    r.table(["bid", "price pts", "tech", "deliv pts", "record", "total"],
            [[NAMES[i], S[0][i], S[1][i], S[2][i], S[3][i], V[i]] for i in range(4)],
            ["", ".3f", ".1f", ".3f", ".1f", ".4f"])
    win = max(range(4), key=lambda i: V[i])
    r.kv("winner", NAMES[win])
    r.line()
# ranking by price alone and its relation to the weighted scores
r.line("Lowest price: " + NAMES[min(range(4), key=lambda i: P[i])])
Vr = res["ratio"][1]
order = sorted(range(4), key=lambda i: -Vr[i])
r.line("Ranking under the ratio rule: " + " > ".join(NAMES[i] for i in order))
r.kv("gap between first and second (points)", Vr[order[0]] - Vr[order[1]], ".4f")
# rank reversal by ADDING a bidder that cannot win
t = WI["extra_bidder"]
P2, T2, D2, R2 = P + [t[1]], T_ + [t[2]], D_ + [t[3]], R_ + [t[4]]
r.line()
r.line(f"Add bidder {t[0]}: price {t[1]:.0f}, technical {t[2]:.0f}, delivery {t[3]:.0f}, record {t[4]:.0f}")
rows = []
for rule in ("ratio", "minmax"):
    V0 = res[rule][1]
    V1 = totals(P2, T2, D2, R2, W, rule)
    rows.append([rule, "before", NAMES[max(range(4), key=lambda i: V0[i])], V0[1], V0[3]])
    rows.append([rule, "after", (NAMES + [t[0]])[max(range(5), key=lambda i: V1[i])], V1[1], V1[3]])
r.table(["rule", "set", "winner", "score Q", "score S"], rows, ["", "", "", ".4f", ".4f"])
V1 = totals(P2, T2, D2, R2, W, "ratio")
r.kv("new bidder's own score (ratio rule)", V1[4], ".4f")
r.kv("Q minus S before", Vr[1] - Vr[3], ".4f")
r.kv("Q minus S after", V1[1] - V1[3], ".4f")
if MAIN:
    r.save(c.out("l_score"))
c.publish(score_Q=Vr[1], score_S=Vr[3], score_gap=Vr[1] - Vr[3], score_gap_after=V1[1] - V1[3])

# ---------------------------------------------------------------------- e-sens
r = Report()
S, V = res["ratio"]
cols = list(zip(*S))
order = sorted(range(4), key=lambda i: -V[i])
i1, i2 = order[0], order[1]
r.line("Fragility of the ratio-rule ranking: %s first, %s second" % (NAMES[i1], NAMES[i2]))
r.kv("margin", V[i1] - V[i2], ".4f", "points")
r.line()
# [start: cross]
crit_names = ["price", "technical", "delivery", "record"]
rows = []
for j in range(4):
    x = m.crossing_weight(cols[i1], cols[i2], W, j)
    ok = x is not None and 0.0 <= x <= 1.0 and cols[i1][j] != cols[i2][j]
    rows.append([crit_names[j], W[j], x if ok else float("nan"),
                 (x - W[j]) / W[j] * 100 if ok else float("nan")])
# [end: cross]
r.table(["criterion", "base w", "tie w*", "change %"], rows, ["", ".3f", ".4f", ".2f"])
r.line("  tie w*: the weight at which the two top bids score equally (others rescaled)")
r.line()
r.line("A relative change of each weight by +-5 %, the others rescaled:")
rows = []
for j in range(4):
    for sign in (-1, 1):
        w2 = m.reweight(W, j, W[j] * (1 + 0.05 * sign))
        V2 = m.weighted(S, w2)
        win = max(range(4), key=lambda i: V2[i])
        rows.append([crit_names[j], f"{sign * 5:+d} %", w2[j], NAMES[win], V2[1] - V2[3]])
r.table(["criterion", "shift", "new w", "winner", "Q - S"], rows, ["", "", ".4f", "", ".4f"])
r.line()
# Monte Carlo over weights drawn from a Dirichlet distribution centred on W
conc = WI["dir_alpha_conc"]
n_mc = int(WI["mc_n"])
rnd = random.Random(int(WI["mc_seed"]))
# [start: dir]
wins = [0, 0, 0, 0]
for _ in range(n_mc):
    g = [rnd.gammavariate(conc * w, 1.0) for w in W]
    tot = sum(g)
    Vw = m.weighted(S, [x / tot for x in g])
    wins[max(range(4), key=lambda i: Vw[i])] += 1
# [end: dir]
r.line(f"Weights drawn from Dirichlet(concentration {conc:.0f} x base weights), n = {n_mc}")
rows = []
for i in range(4):
    p = wins[i] / n_mc
    rows.append([NAMES[i], p, math.sqrt(p * (1 - p) / n_mc)])
r.table(["bid", "P(first)", "se"], rows, ["", ".4f", ".4f"])
sd_w = [math.sqrt(W[j] * (1 - W[j]) / (conc + 1)) for j in range(4)]
r.line("Spread of the drawn weights: sd = sqrt(w (1 - w)/(conc + 1))")
r.table(["criterion", "base w", "sd", "sd / w"], [[crit_names[j], W[j], sd_w[j], sd_w[j] / W[j]]
        for j in range(4)], ["", ".2f", ".4f", ".3f"])
if MAIN:
    r.save(c.out("l_sens"))
c.publish(cross_price=m.crossing_weight(cols[i1], cols[i2], W, 0), cross_deliv=m.crossing_weight(cols[i1], cols[i2], W, 2),
          cross_tech=m.crossing_weight(cols[i1], cols[i2], W, 1), dir_p_Q=wins[1] / n_mc,
          dir_p_S=wins[3] / n_mc, dir_n=n_mc)

# ---------------------------------------------------------------------- e-tco
r = Report()
MS = c.TC["payment_milestones"]
life = BD["life_years"]
r.line("Present value from first principles (A-1228)")
r.kv("progress payments (year, share)", "  ".join(f"({t:g}, {s:g})" for t, s in MS))
r.kv("sum of the shares", sum(s for _, s in MS), ".2f")
# [start: pv]
def pv_stream(flows, r):
    return sum(x / (1.0 + r) ** t for t, x in flows)
def annuity(r, n):
    return n if r == 0 else (1 - (1 + r) ** -n) / r
# [end: pv]
rb = BD["r_base"]
yr = pv_stream([(t, 1.0) for t in range(1, life + 1)], rb)
r.kv(f"year-by-year sum of 20 payments of 1 at r = {rb}", yr, ".6f")
r.kv("closed form (1 - (1+r)^-n)/r", annuity(rb, life), ".6f")
r.kv("difference", yr - annuity(rb, life), ".2e")
r.kv("same at r = 0.06, n = 5, 10, 20, 40", "  ".join(f"{annuity(rb, n):.4f}" for n in (5, 10, 20, 40)))
r.kv("limit 1/r as n grows", 1 / rb, ".4f")
r.line()
r.line("Annual cost of each bid: opex + spares + downtime hours x cost/hour")
rows = []
for i in range(4):
    rows.append([NAMES[i], BD["price"][i], BD["opex_per_year"][i], BD["spares_per_year"][i],
                 BD["downtime_h_per_year"][i] * BD["downtime_cu_per_h"], annual(i)])
r.table(["bid", "price", "opex", "spares", "downtime", "annual"], rows, ["", ".1f", ".2f", ".2f", ".2f", ".2f"])
r.line()
r.line(f"Total cost of ownership over {life} years against the discount rate")
rows = []
for rr in BD["r_grid"]:
    t_ = [m.tco(BD["price"][i], MS, annual(i), life, rr, c.OPEN_YEARS) for i in range(4)]
    best = min(range(4), key=lambda i: t_[i])
    rows.append([rr] + t_ + [NAMES[best]])
r.table(["r", "P", "Q", "R", "S", "cheapest"], rows, [".2f", ".2f", ".2f", ".2f", ".2f", ""])
pvf = sum(s / (1 + rb) ** t for t, s in MS)
r.line()
r.kv("present-value factor of the payment schedule at r = 0.06", pvf, ".5f")
r.kv("price of S paid at once at time 0 (factor 1)", BD["price"][3], ".2f")
r.kv("price of S as discounted progress payments", BD["price"][3] * pvf, ".3f")
r.line()
# [start: breakeven]
def diff(rr, a=3, b=1):
    return m.tco(P[a], MS, annual(a), life, rr, c.OPEN_YEARS) - m.tco(P[b], MS, annual(b), life, rr, c.OPEN_YEARS)
r_star = m.solve_bisect(diff, 0.0, 0.5)
# [end: breakeven]
r.kv("rate where S and Q cost the same", r_star, ".6f")
r.kv("TCO of S at that rate", m.tco(P[3], MS, annual(3), life, r_star, c.OPEN_YEARS), ".4f")
r.kv("TCO of Q at that rate", m.tco(P[1], MS, annual(1), life, r_star, c.OPEN_YEARS), ".4f")
r.kv("undiscounted (r = 0): S minus Q", diff(0.0), ".3f")
r.kv("r = 0.15: S minus Q", diff(0.15), ".3f")
r.kv("price-only ranking winner", NAMES[min(range(4), key=lambda i: P[i])])
r.line()
r.line("Equal annual cost (EAC) for bid Q at different lives, r = 0.06")
rows = []
for n in c.TC["eaf_lives"]:
    pvp = sum(BD["price"][1] * s / (1 + rb) ** t for t, s in MS)
    eac = pvp * m.crf(rb, n) + annual(1)
    rows.append([n, m.crf(rb, n), pvp * m.crf(rb, n), eac])
r.table(["life a", "CRF", "price/yr", "EAC"], rows, [".0f", ".5f", ".4f", ".4f"])
if MAIN:
    r.save(c.out("l_tco"))
c.publish(tco_r_star=r_star, tco_S_06=m.tco(P[3], MS, annual(3), life, rb, c.OPEN_YEARS), tco_Q_06=m.tco(P[1], MS, annual(1), life, rb, c.OPEN_YEARS),
          annuity_06_20=annuity(rb, life), pvf_06=pvf)

# ---------------------------------------------------------------------- e-make
r = Report()
MB = c.MB
r.line("Make or buy (A-1229)")
Fm, vm, Fb, vb = MB["F_make"], MB["v_make"], MB["F_buy"], MB["v_buy"]
pen = MB["extra_days_make"] * MB["delay_cost_cu_per_day"]
# [start: mb]
q0 = m.breakeven_Q(Fm, vm, Fb, vb)
q1 = m.breakeven_Q(Fm, vm, Fb, vb, pen)
# [end: mb]
r.kv("make: fixed + per unit", f"{Fm:.0f} + {vm:.1f} Q")
r.kv("buy: fixed + per unit", f"{Fb:.0f} + {vb:.1f} Q")
r.kv("schedule penalty of making", pen, ".2f", f"cu ({MB['extra_days_make']:.0f} d x {MB['delay_cost_cu_per_day']})")
r.kv("break-even Q*, cost alone", q0, ".4f")
r.kv("break-even Q*, with the penalty", q1, ".4f")
r.line()
rows = []
for Q in (4, 8, 12, 14, 16, 20, 30):
    mk, by = m.total_make(Q, Fm, vm), m.total_make(Q, Fb, vb)
    rows.append([Q, mk, mk + pen, by, "make" if mk + pen < by else "buy"])
r.table(["Q", "make", "make+pen", "buy", "cheaper"], rows, [".0f", ".2f", ".2f", ".2f", ""])
r.line()
med, s = MB["Q_median"], MB["Q_logsd"]
EQ = m.expected_lognormal(med, s)
r.line(f"The need Q is uncertain: lognormal, median {med:.0f}, log-sd {s}")
r.kv("mean need E[Q]", EQ, ".4f")
r.kv("P(Q > Q*), cost alone", m.p_make_cheaper(q0, med, s), ".4f")
r.kv("P(Q > Q*), with the penalty", m.p_make_cheaper(q1, med, s), ".4f")
r.kv("expected cost of making (with penalty)", Fm + vm * EQ + pen, ".3f")
r.kv("expected cost of buying", Fb + vb * EQ, ".3f")
r.kv("make minus buy at the MEDIAN need", (Fm + vm * med + pen) - (Fb + vb * med), ".3f")
r.kv("make minus buy at the MEAN need", (Fm + vm * EQ + pen) - (Fb + vb * EQ), ".3f")
rnd = random.Random(62)
n_mc = 200000
dsum = 0.0
dsq = 0.0
wins_make = 0
for _ in range(n_mc):
    Q = med * math.exp(s * rnd.gauss(0, 1))
    dlt = (Fm + vm * Q + pen) - (Fb + vb * Q)
    dsum += dlt
    dsq += dlt * dlt
    wins_make += dlt < 0
mean_d = dsum / n_mc
se_d = math.sqrt((dsq / n_mc - mean_d ** 2) / n_mc)
r.kv("Monte Carlo n", n_mc)
r.kv("mean of (make - buy)", mean_d, ".3f")
r.kv("standard error of that mean", se_d, ".3f")
r.kv("exact mean of (make - buy)", (Fm + vm * EQ + pen) - (Fb + vb * EQ), ".3f")
r.kv("share of histories where making is cheaper", wins_make / n_mc, ".4f")
r.kv("se of that share", math.sqrt(wins_make / n_mc * (1 - wins_make / n_mc) / n_mc), ".4f")
if MAIN:
    r.save(c.out("l_make"))
    c.publish(mb_q0=q0, mb_q1=q1, mb_p_make=m.p_make_cheaper(q1, med, s), mb_mean_diff=mean_d,
              mb_se=se_d, mb_n=n_mc, mb_exact_diff=(Fm + vm * EQ + pen) - (Fb + vb * EQ))
