r"""Chapter 66 worked examples 66-1 to 66-4: the programs that CHECK the hand solutions printed in the book.
Each example prints to expected/weK.txt.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch66/we.py"""
import math
import random

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
m62 = c.m62
V = {}


def save(r, name):
    if MAIN:
        r.save(c.out(name))


def se_of(xs):
    mu = sum(xs) / len(xs)
    return mu, math.sqrt(sum((x - mu) ** 2 for x in xs) / (len(xs) - 1) / len(xs))


# ====================================================================== WE 66-1  Markov availability
CH = c.CH
MTBF = [CH["reactor"]["mtbf_d"], c.CY_MTBF, CH["synthesis"]["mtbf_d"], CH["transport"]["mtbf_d"]]
MTTR = [CH["reactor"]["mttr_d"], c.CY_MTTR[1], CH["synthesis"]["mttr_d"], CH["transport"]["mttr_d"]]
LAM = [1 / x for x in MTBF]
MU = [1 / x for x in MTTR]
LINES = {"FDG (C,T)": [1, 3], "reactor product (R,S,T)": [0, 2, 3]}
r = Report()
r.line("WE 66-1: availability of reactor, cyclotron, synthesis, transport (A-1301)")
r.line("Step 1: two units, R and T, one crew, R first: the four states by hand")
lR, lT, mR, mT = LAM[0], LAM[3], MU[0], MU[3]
r.kv("lambda_R", lR, ".6f", "per d")
r.kv("mu_R", mR, ".4f", "per d")
r.kv("lambda_T", lT, ".6f", "per d")
r.kv("mu_T", mT, ".4f", "per d")
# states: 0 both up, 1 R failed, 2 T failed, 3 both failed; one crew repairs R first when both are down
Q2 = m.chain_generator([lR, lT], [mR, mT], 1, [0, 1])
pi2 = m.steady(Q2)
# hand elimination: balance of state 1 (R failed, T up) and state 2 (T failed, R up)
# [start: two]
# pi0 lR = pi1 mR + pi2*0 ... solved numerically; check with the product form
Q2b = m.chain_generator([lR, lT], [mR, mT], 2, [0, 1])
pi2b = m.steady(Q2b)
# [end: two]
r.table(["state", "one crew", "two crews", "product of A"],
        [["both up", pi2[0], pi2b[0], m.a_inherent(MTBF[0], MTTR[0]) * m.a_inherent(MTBF[3], MTTR[3])],
         ["R failed", pi2[1], pi2b[1], (1 - m.a_inherent(MTBF[0], MTTR[0])) * m.a_inherent(MTBF[3], MTTR[3])],
         ["T failed", pi2[2], pi2b[2], m.a_inherent(MTBF[0], MTTR[0]) * (1 - m.a_inherent(MTBF[3], MTTR[3]))],
         ["both failed", pi2[3], pi2b[3], (1 - m.a_inherent(MTBF[0], MTTR[0])) * (1 - m.a_inherent(MTBF[3], MTTR[3]))]],
        ["", ".6f", ".6f", ".6f"])
r.kv("sum of the one-crew probabilities", sum(pi2), ".6f")
r.line()
r.line("Step 2: the full 16-state chain for each line")
res = {}
rows = []
for cr in (1, 2):
    Q = m.chain_generator(LAM, MU, cr, [0, 1, 2, 3])
    pi = m.steady(Q)
    av = {k: m.avail_of(pi, us) for k, us in LINES.items()}
    res[cr] = av
    rows.append([cr] + [av[k] for k in LINES] + [m.avail_of(pi, [0, 1, 2, 3])])
prod = {k: math.prod(m.a_inherent(MTBF[i], MTTR[i]) for i in us) for k, us in LINES.items()}
rows.append(["product"] + [prod[k] for k in LINES] + [math.prod(m.a_inherent(a, b) for a, b in zip(MTBF, MTTR))])
r.table(["crews", "FDG", "reactor product", "all four up"], rows, ["", ".5f", ".5f", ".5f"])
r.line()
r.line("Step 3: the cost of sharing one crew, in days per 365.25-day year")
for k in LINES:
    r.kv(k + ": one crew vs independent", (prod[k] - res[1][k]) * 365.25, ".2f", "d")
r.line()
r.line("Step 4: event simulation, one crew, R first, 20 batches of 40000 d")
rnd = random.Random(int(CH["mc_seed"]) + 7)
NB, DAYS = 20, 40000.0
sims = [m.simulate_lines(LAM, MU, 1, [0, 1, 2, 3], LINES, DAYS, rnd) for _ in range(NB)]
sim = {}
rows = []
for k in LINES:
    mu_, se = se_of([s[k] for s in sims])
    sim[k] = (mu_, se)
    rows.append([k, mu_, se, res[1][k], (mu_ - res[1][k]) / se])
r.table(["line", "simulated", "se", "16-state", "diff/se"], rows, ["", ".5f", ".5f", ".5f", ".2f"])
r.kv("batches", NB)
r.kv("total simulated days", NB * DAYS, ".0f")
V.update(we1_fdg_1=res[1]["FDG (C,T)"], we1_rp_1=res[1]["reactor product (R,S,T)"], we1_fdg_2=res[2]["FDG (C,T)"],
         we1_rp_2=res[2]["reactor product (R,S,T)"], we1_fdg_prod=prod["FDG (C,T)"],
         we1_rp_prod=prod["reactor product (R,S,T)"], we1_sim_fdg=sim["FDG (C,T)"][0],
         we1_sim_fdg_se=sim["FDG (C,T)"][1], we1_sim_rp=sim["reactor product (R,S,T)"][0],
         we1_sim_rp_se=sim["reactor product (R,S,T)"][1], we1_pi2_0=pi2[0], we1_pi2_1=pi2[1], we1_pi2_2=pi2[2],
         we1_pi2_3=pi2[3])
save(r, "we1")

# ====================================================================== WE 66-2  Poisson spares
S62 = data.reg("procure62.spares")
nU, nS = int(c.WI["we2_site_units"]), int(c.WI["we2_sites"])
lam, Lyr = S62["lam_per_year"], S62["lead_years"]
r = Report()
r.line("WE 66-2: spares for %d units at %d sites (Chapter 62's item)" % (nU, nS))
mu_all = nU * lam * Lyr
mu_site = mu_all / nS
r.kv("units", nU)
r.kv("sites", nS)
r.kv("lambda per unit", lam, ".2f", "per a")
r.kv("replenishment lead time", Lyr, ".2f", "a")
r.kv("mu, whole fleet", mu_all, ".4f")
r.kv("mu, one site", mu_site, ".4f")
r.line()
# [start: pmf]
def table(mu, kmax):
    return [[k, m62.pois_pmf(k, mu), m62.pois_cdf(k, mu),
             1 - m62.pois_cdf(k - 1, mu) if k else 1.0]
            for k in range(kmax + 1)]
# [end: pmf]
r.line("One site (mu = %.2f): P(K=k), P(K<=k), P(K>=k)" % mu_site)
r.table(["k", "P(K=k)", "P(K<=k)", "P(K>=k)"], table(mu_site, 5), [".0f", ".5f", ".5f", ".5f"])
r.line("Whole fleet (mu = %.2f)" % mu_all)
r.table(["k", "P(K=k)", "P(K<=k)", "P(K>=k)"], table(mu_all, 7), [".0f", ".5f", ".5f", ".5f"])
def need(mu, tgt):
    s = 1
    while m62.pois_cdf(s - 1, mu) < tgt:
        s += 1
    return s
rows = []
for tgt in (0.90, 0.95, 0.99):
    sg, sp = need(mu_site, tgt), need(mu_all, tgt)
    rows.append([tgt, sg, nS * sg, sp, nS * sg - sp])
r.table(["target", "S per site", "S sites total", "S pooled", "extra from splitting"], rows,
        [".2f", ".0f", ".0f", ".0f", ".0f"])
S_site, S_pool = need(mu_site, 0.95), need(mu_all, 0.95)
r.kv("mean units short, one site, stock %d" % S_site, m.ebo(S_site, mu_site), ".5f")
r.kv("mean units short, %d sites together" % nS, nS * m.ebo(S_site, mu_site), ".5f")
r.kv("mean units short, one pool of %d" % S_pool, m.ebo(S_pool, mu_all), ".5f")
key = 4

r.kv("Chapter 62 published count (spares.count_for_target)", key, ".0f")
V.update(we2_mu_site=mu_site, we2_mu_all=mu_all, we2_S_site=S_site, we2_S_pool=S_pool,
         we2_ebo_site=m.ebo(S_site, mu_site), we2_ebo_pool=m.ebo(S_pool, mu_all))
save(r, "we2")

# ====================================================================== WE 66-3  FMEA
F = c.FM
modes, S, O, D, share, hidden = F["modes"], F["S"], F["O"], F["D"], F["share"], F["hidden"]
npump = int(c.WI["we3_pump_count"])
lamp = c.COMP["pump_ftr_per_h"]
r = Report()
r.line("WE 66-3: FMEA of a generic cooling pump, %d pumps (A-1303, A-1317)" % npump)
rp = m.rpn(S, O, D)
D2 = [d * d for d in D]
rp2 = m.rpn(S, O, D2)
rk, rk2 = m.ranks(rp), m.ranks(rp2)
r.kv("pump failure-to-run rate (Chapter 38)", lamp, ".1e", "per h")
r.kv("pump failures per year, fleet of %d" % npump, npump * lamp * 8760, ".4f")
rows = []
for i, nm in enumerate(modes):
    rows.append([nm, S[i], O[i], D[i], rp[i], rk[i], npump * lamp * share[i] * 8760, rp2[i], rk2[i]])
r.table(["mode", "S", "O", "D", "RPN", "rank", "per a", "RPN D^2", "rank D^2"], rows,
        ["", ".0f", ".0f", ".0f", ".0f", ".0f", ".4f", ".0f", ".0f"])
flips = [(modes[i], modes[j]) for i in range(8) for j in range(i + 1, 8)
         if rp[i] != rp[j] and rp2[i] != rp2[j] and (rp[i] > rp[j]) != (rp2[i] > rp2[j])]
r.kv("pairs whose order flips under D -> D^2", len(flips))
for a, b in flips:
    r.line("  " + a + " / " + b)
top3 = sorted(range(8), key=lambda i: -rp[i])[:3]
r.kv("failures per year carried by the top three by RPN", sum(npump * lamp * share[i] * 8760 for i in top3), ".4f")
topr = sorted(range(8), key=lambda i: -share[i])[:3]
r.kv("failures per year carried by the top three by rate", sum(npump * lamp * share[i] * 8760 for i in topr), ".4f")
r.kv("modes with severity at or above the action level",
     sum(1 for s in S if s >= c.FS["action_priority_severity_min"]))
r.kv("their share of the pump failure rate", sum(share[i] for i in range(8) if S[i] >= c.FS["action_priority_severity_min"]), ".2f")
V.update(we3_nflip=len(flips), we3_fleet_year=npump * lamp * 8760, we3_top3_rpn_rate=sum(npump * lamp * share[i] * 8760 for i in top3),
         we3_top3_rate=sum(npump * lamp * share[i] * 8760 for i in topr))
save(r, "we3")

# ====================================================================== WE 66-4  schedule and supply
SC = c.SC
G14 = "companion/ch14/expected/l_hrr_cycle.txt"
cyc = c.read_kv(G14, "cycles per year")
out_d = c.read_kv(G14, "teaching outage between cycles")
qp = float(data.reg("ch27.unit_out_probability"))
a_week = float(c.read_row("companion/ch05/expected/we8_lu177.txt", "reactor")[2])
W = int(SC["weeks"])
plan0 = cyc * out_d / 7.0
q_u = 1 - a_week / (1 - plan0 / W)
r = Report()
r.line("WE 66-4: the year's outages against weekly supply (A-1314)")
r.kv("planned weeks, standard outages only", plan0, ".3f", "wk")
r.kv("unplanned weekly unavailability (from Chapter 5's 0.80)", q_u, ".4f")
r.kv("partner weekly outage probability (Chapter 27)", qp, ".2f")
long_ = [j for j in SC["pm_jobs_d"] if j > SC["shared_outage_d"]]
cap = SC["shared_outage_d"]
r.line()
rows = []
rnd = random.Random(int(data.reg("ops66.records")["seed"]) + 200)
NY = 20000
res = {}
for n_ext in (0, 4, 2, 1):
    extra_d = 0.0 if n_ext == 0 else sum(j - cap for j in long_) * cyc / n_ext
    plan_w = plan0 + extra_d / 7.0
    p_down = 1 - (1 - plan_w / W) * (1 - q_u)
    ind = p_down * qp * W
    avoid = q_u * qp * W
    xs = [m.weeks_without_supply(rnd, W, plan_w, q_u, qp, False) for _ in range(NY)]
    ys = [m.weeks_without_supply(rnd, W, plan_w, q_u, qp, True) for _ in range(NY)]
    mx, sx = se_of(xs)
    my, sy = se_of(ys)
    res[n_ext] = (plan_w, p_down, ind, avoid, mx, sx, my, sy)
    rows.append([("none" if n_ext == 0 else "every %d" % n_ext), extra_d, plan_w, 1 - p_down, ind, mx, sx, avoid, my, sy])
r.table(["long jobs", "extra d/a", "planned wk", "reactor wk avail"], [x[:4] for x in rows],
        ["", ".1f", ".2f", ".4f"])
r.table(["long jobs", "any:formula", "sim", "se", "avoid:formula", "sim", "se"],
        [[x[0]] + x[4:] for x in rows], ["", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
r.kv("years simulated per cell", NY)
r.line()
r.line("Reactor-only Mo-99 weeks lost per year = planned + unplanned weeks")
for n_ext, v in res.items():
    r.kv("long jobs " + ("none" if n_ext == 0 else "every %d" % n_ext), W * v[1], ".2f", "wk")
V.update(we4_plan0=plan0, we4_qu=q_u)
for n_ext, v in res.items():
    V["we4_plan_w_%d" % n_ext] = v[0]
    V["we4_anywhere_%d" % n_ext] = v[2]
    V["we4_avoid_%d" % n_ext] = v[3]
    V["we4_sim_any_%d" % n_ext] = v[4]
    V["we4_sim_any_se_%d" % n_ext] = v[5]
    V["we4_sim_avoid_%d" % n_ext] = v[6]
    V["we4_sim_avoid_se_%d" % n_ext] = v[7]
V["we4_years"] = NY
save(r, "we4")
c.publish(**V)
