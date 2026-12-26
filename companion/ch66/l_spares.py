r"""Lesson g-spares: many items, criticality, pooling, repairable turnaround and the coupling to MTTR (A-1306, A-1307).
The one-item Poisson model is Chapter 62's (m62.pois_cdf); its published count is read by name.  Raw strings only."""
import json
import math
import os
import random

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
c.WRITE = MAIN
m62 = c.m62
SP = c.SP
S62 = data.reg("procure62.spares")
r = Report()
mu62 = S62["n_units"] * S62["lam_per_year"] * S62["lead_years"]
def need(mu, target):
    """smallest S with P(K < S) >= target; P(K < S) = pois_cdf(S-1, mu) in Chapter 62's function."""
    S = 1
    while m62.pois_cdf(S - 1, mu) < target:
        S += 1
    return S
key = json.load(open(os.path.join(ROOT, "companion", "ch62", "expected", "handover.json"), encoding="utf-8"))["spares.count_for_target"]["value"]
r.line("Chapter 62's single item, re-read: 12 units, 0.12 per a, lead 0.75 a")
r.kv("mu = n lambda L", mu62, ".4f")
r.kv("S for 0.95 (this chapter's call)", need(mu62, S62["target"]))
r.kv("Chapter 62 key spares.count_for_target", key, ".0f")
r.line()
items = SP["items"]
cls = SP["class_target"]
mus = [n * lam * L for _, n, lam, L, _, _ in items]
prices = [p for *_, p, _ in items]
r.line("Seven items, stocked to the target of their class (A 0.99, B 0.95, C 0.80)")
rows, tot = [], 0.0
Sreq = []
for (nm, n, lam, L, p, cl), mu in zip(items, mus):
    S = need(mu, cls[cl])
    Sreq.append(S)
    tot += S * p
    rows.append([nm, cl, n, mu, S, m62.pois_cdf(S - 1, mu), m.ebo(S, mu), S * p])
r.table(["item", "cls", "n", "mu", "S", "P(K<S)", "EBO", "price"], rows,
        ["", "", ".0f", ".3f", ".0f", ".4f", ".5f", ".0f"])
r.kv("total price of the class-target stock", tot, ".0f", "relative units")
r.kv("sum of EBO at that stock", sum(m.ebo(s, mu) for s, mu in zip(Sreq, mus)), ".5f")
r.line()
# [start: greedy]
def greedy(mus, prices, budget):
    S, spent = [0] * len(mus), 0.0
    while True:
        gains = [(m.ebo(S[i], mus[i]) - m.ebo(S[i] + 1, mus[i]))
                 / prices[i] if spent + prices[i] <= budget else 0.0
                 for i in range(len(mus))]
        i = max(range(len(mus)), key=lambda j: gains[j])
        if gains[i] <= 0:
            return S, spent
        S[i] += 1
        spent += prices[i]
# [end: greedy]
B = SP["price_budget"]
Sg, spent = greedy(mus, prices, B)
assert (Sg, spent) == m.greedy_stock(mus, prices, B)
r.line("Greedy by EBO reduction per price, budget %.0f" % B)
rows = [[items[i][0], items[i][5], Sg[i], Sreq[i], m62.pois_cdf(Sg[i] - 1, mus[i]) if Sg[i] else 0.0, cls[items[i][5]],
         m.ebo(Sg[i], mus[i]), m.ebo(Sreq[i], mus[i])] for i in range(7)]
r.table(["item", "cls", "S gr", "S cl", "P(K<S) gr", "target", "EBO gr", "EBO cl"], rows,
        ["", "", ".0f", ".0f", ".4f", ".2f", ".5f", ".5f"])
r.kv("items whose class target the greedy stock misses",
     sum(1 for i in range(7) if (m62.pois_cdf(Sg[i] - 1, mus[i]) if Sg[i] else 0.0) < cls[items[i][5]]))
r.kv("price spent, greedy", spent, ".0f")
r.kv("sum of EBO, greedy", sum(m.ebo(s, mu) for s, mu in zip(Sg, mus)), ".5f")
r.kv("sum of EBO, class stock", sum(m.ebo(s, mu) for s, mu in zip(Sreq, mus)), ".5f")
r.line()
sites = SP["pool_sites"]
musite = mu62 / sites
Ssep = need(musite, S62["target"])
r.line("Pooling: Chapter 62's 12 units as %d sites of %d, target 0.95" % (sites, S62["n_units"] // sites))
r.kv("mu per site", musite, ".4f")
r.kv("S per site", Ssep)
r.kv("S total, separate pools", sites * Ssep)
r.kv("S, one pool", need(mu62, S62["target"]))
rows = []
for sx in (1, 2, 3, 4, 6):
    rows.append([sx, need(mu62 / sx, 0.95) * sx, need(mu62, 0.95), need(mu62 / sx, 0.99) * sx, need(mu62, 0.99)])
r.table(["sites", "sep 0.95", "pool 0.95", "sep 0.99", "pool 0.99"], rows, [".0f", ".0f", ".0f", ".0f", ".0f"])
r.line()
# repairable turnaround: lognormal with the same mean
LR, FR = SP["sim_runs"], SP["sim_failures"]
rnd = random.Random(int(SP["mc_seed"]))
Lyr, rate = S62["lead_years"], S62["n_units"] * S62["lam_per_year"]
s_ln = c.MT["repair_log_sd"]
mu_ln = math.log(Lyr) - 0.5 * s_ln ** 2      # mean of the lognormal equals Lyr
# [start: palm]
def simulate_tail(S, rate, draw, nfail, rnd):
    """fraction of failures finding S or more orders open; one draw() each."""
    t, open_, hits = 0.0, [], 0
    for _ in range(nfail):
        t += rnd.expovariate(rate)
        open_ = [a for a in open_ if a > t]
        hits += len(open_) >= S
        open_.append(t + draw())
    return hits / nfail
# [end: palm]
r.line("Turnaround: fixed against lognormal (log-sd %.1f), same mean %.2f a" % (s_ln, Lyr))
rows = []
palm = {}
for S in (1, 2, 3, 4):
    vf = [simulate_tail(S, rate, lambda: Lyr, FR, rnd) for _ in range(LR)]
    vl = [simulate_tail(S, rate, lambda: rnd.lognormvariate(mu_ln, s_ln), FR, rnd) for _ in range(LR)]
    ex = 1 - m62.pois_cdf(S - 1, mu62)
    mf, ml = sum(vf) / LR, sum(vl) / LR
    sf = math.sqrt(sum((x - mf) ** 2 for x in vf) / (LR - 1) / LR)
    sl = math.sqrt(sum((x - ml) ** 2 for x in vl) / (LR - 1) / LR)
    palm[S] = (mf, sf, ml, sl, ex)
    rows.append([S, ex, mf, sf, ml, sl, (ml - ex) / sl])
r.table(["S", "Poisson", "fixed L", "se", "lognormal", "se", "(logn-P)/se"], rows,
        [".0f", ".5f", ".5f", ".5f", ".5f", ".5f", ".2f"])
r.kv("runs", LR)
r.kv("failures per run", FR)
r.line()
# coupling to the MTTR of Chapter 5
phi, Ld = c.LG["part_share"], c.LG["lead_d"]
d = phi / c.CY_MTBF
r.line("Stockout wait inside the cyclotron chain MTTR (A-1307)")
r.kv("part-demand rate  phi / MTBF", d, ".5f", "per d")
r.kv("mean orders open  mu = d L", d * Ld, ".4f")
# [start: wait]
def mean_wait(S, d, L, n=20000):
    """E[(L - G)^+], G ~ Gamma(S, d) = integral of P(Poisson(d x) >= S)."""
    h = L / n
    tot = 0.0
    for i in range(n):
        x = (i + 0.5) * h
        tot += 1.0 - sum(math.exp(-d * x) * (d * x) ** k / math.factorial(k) for k in range(S))
    return tot * h
# [end: wait]
rnd2 = random.Random(int(c.LG["mc_seed"]))
NS = int(c.LG["sim_failures"])
rows, wt = [], {}
for S in (0, 1, 2, 3):
    ex = mean_wait(S, d, Ld)
    t = [0.0]
    ts = []
    for _ in range(NS):
        t.append(t[-1] + rnd2.expovariate(d))
    for j in range(1, NS + 1):
        ts.append(Ld if S == 0 else (0.0 if j <= S else max(0.0, t[j - S] + Ld - t[j])))
    mean = sum(ts) / NS
    NBt = 20                                   # delays are correlated: use batch means for the se
    bm = [sum(ts[q * (NS // NBt):(q + 1) * (NS // NBt)]) / (NS // NBt) for q in range(NBt)]
    se = math.sqrt(sum((x - mean) ** 2 for x in bm) / (NBt - 1) / NBt)
    wt[S] = (ex, mean, se)
    rows.append([S, ex, mean, se, (mean - ex) / se if se > 0 else "-", phi * ex, 1 - m62.pois_cdf(S - 1, d * Ld) if S else 1.0])
r.table(["S", "exact E[wait] d", "simulated", "se", "diff/se", "phi E[wait] d", "P(empty)"], rows,
        [".0f", ".4f", ".4f", ".4f", ".2f", ".4f", ".4f"])
r.kv("part demands simulated per row", NS)
r.kv("batches for the se of the mean", NBt)
r.line()
# the S = 2 row sits 2.4 se low: repeat it with independent seeds, one million demands each
seed_means = []
for sd_ in range(5):
    rr_ = random.Random(int(c.LG["mc_seed"]) + 1 + sd_)
    tt_ = [0.0]
    for _ in range(1000000):
        tt_.append(tt_[-1] + rr_.expovariate(d))
    seed_means.append(sum(max(0.0, tt_[j - 2] + Ld - tt_[j]) for j in range(3, 1000001)) / 999998)
sm_ = sum(seed_means) / 5
se_sm = math.sqrt(sum((x - sm_) ** 2 for x in seed_means) / 4 / 5)
r.line("S = 2 repeated: five independent seeds of one million demands")
r.kv("mean of the five", sm_, ".4f", "d")
r.kv("se from the spread of the five", se_sm, ".4f", "d")
r.kv("exact", wt[2][0], ".4f", "d")
r.kv("difference / se", (sm_ - wt[2][0]) / se_sm, ".2f")
r.line()
MT = c.MT
act, adm = MT["active_share"] * c.CY_MTTR[1], MT["admin_share"] * c.CY_MTTR[1]
rows = []
for S in (0, 1, 2, 3):
    mttr_eff = act + adm + phi * wt[S][0]
    rows.append([S, mttr_eff, m.a_inherent(c.CY_MTBF, mttr_eff), (1 - m.a_inherent(c.CY_MTBF, mttr_eff)) * 250])
r.table(["S", "MTTR d", "A", "days lost /250"], rows, [".0f", ".3f", ".5f", ".2f"])
r.kv("active + admin parts of MTTR (A-1302)", act + adm, ".3f", "d")
if MAIN:
    r.save(c.out("l_spares"))
c.publish(sp_mu62=mu62, sp_S62=need(mu62, 0.95), sp_ch62_key=key, sp_tot_class=tot, sp_spent_greedy=spent,
          sp_ebo_greedy=sum(m.ebo(s, mu) for s, mu in zip(Sg, mus)), sp_ebo_class=sum(m.ebo(s, mu) for s, mu in zip(Sreq, mus)),
          sp_sep_total=sites * Ssep, sp_pool=need(mu62, 0.95),
          sp_palm_S2_fixed=palm[2][0], sp_palm_S2_fixed_se=palm[2][1], sp_palm_S2_logn=palm[2][2],
          sp_palm_S2_logn_se=palm[2][3], sp_palm_S2_exact=palm[2][4],
          sp_wait_S1=wt[1][0], sp_wait_S2=wt[2][0], sp_wait_S1_sim=wt[1][1], sp_wait_S1_se=wt[1][2],
          sp_wait_S2_sim=wt[2][1], sp_wait_S2_rep=sm_, sp_wait_S2_rep_se=se_sm, sp_wait_S2_se=wt[2][2], sp_wait_S0=wt[0][0])
