r"""Chapter 62 worked examples 62-1 to 62-6: the programs that CHECK the hand solutions printed in the
book.  Each example prints to expected/weK.txt.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/we.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
TASKS, WI, WP = c.TASKS, c.WI, c.WP
cday = c.CH["delay_cost_cu_per_day"]
res, length, order = m.cpm(TASKS)

# ====================================================================== WE 62-1  float and crash
r = Report()
r.line("WE 62-1: long-lead float analysis (A-1220, A-1235)")
r.kv("planned project length", length, ".0f", "d")
r.kv("cost of a project day", cday, ".2f", "cu")
r.line()
# [start: we1]
def length_with(changes):
    t = [(n, d + changes.get(n, 0.0), p) for n, d, p in TASKS]
    return m.cpm(t)[1]
scen = [("manufacture +40", {"manufacture": 40.0}),
        ("vdesign +25", {"vdesign": 25.0}),
        ("b_make +25", {"b_make": 25.0}),
        ("manufacture +40, vdesign +25",
         {"manufacture": 40.0, "vdesign": 25.0}),
        ("b_make +25, b_design +6", {"b_make": 25.0, "b_design": 6.0})]
rows = [[nm, length_with(ch) - length, (length_with(ch) - length) * cday]
        for nm, ch in scen]
# [end: we1]
r.table(["scenario", "slip d", "cost cu"], rows, ["", ".0f", ".2f"])
r.line()
r.line("Buying days back on the critical activity manufacture (A-1220)")
rows = []
for dlt in (5, 10, 15, 20, 40):
    new = length_with({"manufacture": -float(dlt)})
    gain = length - new
    rows.append([dlt, new, gain, gain * cday, dlt * cday])
r.table(["cut d", "new length", "gained d", "worth cu", "if all counted"], rows,
        [".0f", ".0f", ".0f", ".2f", ".2f"])
t2 = [(n, d - (20.0 if n == "manufacture" else 0.0), p) for n, d, p in TASKS]
res2, len2, _ = m.cpm(t2)
r.line("After cutting manufacture by 20 d the critical activities are:")
r.line("  " + " ".join(m.critical_names(res2)))
if MAIN:
    r.save(c.out("we1"))

# ====================================================================== WE 62-2  criticality schedule
r = Report()
r.line("WE 62-2: vendor-data criticality schedule (A-1226)")
# [start: we2]
docs = c.VD["docs"]
rows = []
for name, prom, need, sd, cost in docs:
    flt = need - prom
    pl = m.p_late(prom, need, sd)
    el = m.expected_lateness(prom, need, sd)
    rows.append([name, flt, pl, el, el * cost])
rows.sort(key=lambda x: -x[4])
tot = sum(x[4] for x in rows)
# [end: we2]
cum = 0.0
out = []
for i, (name, flt, pl, el, ec) in enumerate(rows, 1):
    cum += ec
    out.append([i, name, flt, pl, el, ec, cum / tot])
r.table(["rank", "document", "float", "P(late)", "E[d]", "E[cu]", "cum share"], out,
        [".0f", "", ".0f", ".4f", ".3f", ".4f", ".4f"])
r.kv("total expected cost", tot, ".4f", "cu")
r.line()
r.line("If every sd were HALVED (the vendor becomes more predictable):")
rows2 = []
for name, prom, need, sd, cost in docs:
    el = m.expected_lateness(prom, need, sd / 2.0)
    rows2.append([name, el * cost])
rows2.sort(key=lambda x: -x[1])
r.kv("total expected cost", sum(x[1] for x in rows2), ".4f", "cu")
r.kv("top document", rows2[0][0])
r.line()
r.line("If every promised day were 10 d EARLIER:")
tot3 = 0.0
for name, prom, need, sd, cost in docs:
    tot3 += m.expected_lateness(prom - 10.0, need, sd) * cost
r.kv("total expected cost", tot3, ".4f", "cu")
if MAIN:
    r.save(c.out("we2"))

# ====================================================================== WE 62-3  make or buy
r = Report()
MB = c.MB
r.line("WE 62-3: make or buy (A-1229)")
Fm, vm, Fb, vb = MB["F_make"], MB["v_make"], MB["F_buy"], MB["v_buy"]
pen = MB["extra_days_make"] * MB["delay_cost_cu_per_day"]
med, sg = MB["Q_median"], MB["Q_logsd"]
# [start: we3]
def qstar(Fm, vm, Fb, vb, pen):
    return (Fm + pen - Fb) / (vb - vm)
def p_make(Fm, vm, Fb, vb, pen):
    q = qstar(Fm, vm, Fb, vb, pen)
    return 1.0 - m.lognorm_cdf(q, med, sg)
base = (Fm, vm, Fb, vb, pen)
cases = [("base", base), ("v_buy +10 %", (Fm, vm, Fb, vb * 1.1, pen)),
         ("v_buy -10 %", (Fm, vm, Fb, vb * 0.9, pen)),
         ("F_make +25 %", (Fm * 1.25, vm, Fb, vb, pen)),
         ("F_make -25 %", (Fm * 0.75, vm, Fb, vb, pen)),
         ("no schedule penalty", (Fm, vm, Fb, vb, 0.0))]
# [end: we3]
rows = [[nm, qstar(*cs), p_make(*cs)] for nm, cs in cases]
r.table(["case", "Q*", "P(Q > Q*)"], rows, ["", ".4f", ".4f"])
EQ = m.expected_lognormal(med, sg)
r.line()
r.kv("mean need E[Q]", EQ, ".4f")
r.kv("Q* of the base case", qstar(*base), ".4f")
r.kv("E[Q] below Q*: buying wins on expectation", EQ < qstar(*base))
r.kv("dQ*/dF_make = 1/(v_buy - v_make)", 1 / (vb - vm), ".4f")
r.kv("dQ*/dv_buy at the base (-(Fm+pen-Fb)/(vb-vm)^2)", -(Fm + pen - Fb) / (vb - vm) ** 2, ".4f")
r.line()
Fm_even = Fb + EQ * (vb - vm) - pen
r.kv("F_make at which E[Q] is the break-even (with penalty)", Fm_even, ".4f", "cu")
r.kv("as a share of the assumed F_make", Fm_even / Fm, ".4f")
r.kv("make minus buy at the mean need, NO penalty", (Fm + vm * EQ) - (Fb + vb * EQ), ".4f", "cu")
if MAIN:
    r.save(c.out("we3"))

# ====================================================================== WE 62-4  bid evaluation
r = Report()
BD = c.BD
NAMES, W = BD["names"], BD["weights"]
P, T_, D_, R_ = BD["price"], BD["technical"], BD["delivery_days"], BD["record"]
r.line("WE 62-4: scorings, a weight shift and a discount rate (A-1227, A-1228)")
# [start: we4]
S = [m.score_price_ratio(P), T_, m.score_min_better(D_), R_]
V = m.weighted(S, W)
first, second = sorted(range(4), key=lambda i: -V[i])[:2]
cols = list(zip(*S))
w_star = m.crossing_weight(cols[first], cols[second], W, 0)
def annual(i):
    return (BD["opex_per_year"][i] + BD["spares_per_year"][i]
            + BD["downtime_h_per_year"][i] * BD["downtime_cu_per_h"])
MS = c.TC["payment_milestones"]
tc = lambda i, rr: m.tco(P[i], MS, annual(i), BD["life_years"], rr, c.OPEN_YEARS)
# [end: we4]
r.table(["bid", "total score", "TCO r=0.06", "TCO r=0.12"],
        [[NAMES[i], V[i], tc(i, 0.06), tc(i, 0.12)] for i in range(4)], ["", ".4f", ".2f", ".2f"])
r.line()
r.kv("first and second by the ratio rule", f"{NAMES[first]} {NAMES[second]}")
r.kv("margin", V[first] - V[second], ".4f", "points")
r.kv("price weight at which they tie", w_star, ".4f")
r.kv("relative change from 0.40", (w_star - W[0]) / W[0] * 100, ".2f", "%")
r.kv("TCO winner at r = 0.06", NAMES[min(range(4), key=lambda i: tc(i, 0.06))])
r.kv("TCO winner at r = 0.12", NAMES[min(range(4), key=lambda i: tc(i, 0.12))])
r.kv("price winner", NAMES[min(range(4), key=lambda i: P[i])])
r.kv("weighted-score winner (ratio rule)", NAMES[first])
rstar = m.solve_bisect(lambda x: tc(3, x) - tc(1, x), 0.0, 0.5)
r.kv("discount rate where S and Q tie", rstar, ".5f")
r.line()
wins = {"price alone": NAMES[min(range(4), key=lambda i: P[i])],
        "weighted score": NAMES[first],
        "TCO at 6 %": NAMES[min(range(4), key=lambda i: tc(i, 0.06))],
        "TCO at 12 %": NAMES[min(range(4), key=lambda i: tc(i, 0.12))]}
r.line("Winners of four questions:")
for k_, v_ in wins.items():
    r.kv("  " + k_, v_)
r.kv("distinct winners among the four", len(set(wins.values())))
if MAIN:
    r.save(c.out("we4"))

# ====================================================================== WE 62-5  lot plan
r = Report()
r.line("WE 62-5: design a lot plan and read a zero-defect result (A-1231, A-1235)")
p1, al, p2, be = WP["p1"], WP["alpha"], WP["p2"], WP["beta"]
# [start: we5]
plan = m.find_plan(p1, al, p2, be)
n, cc = plan
alpha_a = 1 - m.accept_prob(n, cc, p1)
beta_a = m.accept_prob(n, cc, p2)
Nl, nz = WI["lot_N"], WI["lot_zero_n"]
pup = 1 - 0.05 ** (1 / nz)
Dmax = m.max_defectives_zero_found(Nl, nz, 0.05)
# [end: we5]
r.line(f"reader's points: p1 = {p1}, alpha = {al}, p2 = {p2}, beta = {be}")
r.kv("smallest plan (n, c)", f"({n}, {cc})")
r.kv("alpha of that plan", alpha_a, ".4f")
r.kv("beta of that plan", beta_a, ".4f")
r.line()
r.line("The neighbours of the answer")
rows = []
for nn, c_ in ((n - 1, cc), (n, cc), (n + 1, cc), (n, cc - 1), (n, cc + 1)):
    rows.append([f"({nn},{c_})", 1 - m.accept_prob(nn, c_, p1), m.accept_prob(nn, c_, p2)])
r.table(["plan", "alpha", "beta"], rows, ["", ".4f", ".4f"])
r.line()
r.line(f"A delivered lot of {Nl}: {nz} items inspected, none defective")
r.kv("binomial bound p_up", pup, ".5f")
r.kv("3/n rule", 3 / nz, ".5f")
r.kv("p_up x N (binomial)", pup * Nl, ".3f")
r.kv("D max, exact (hypergeometric)", Dmax)
r.kv("P(zero found) at D = Dmax", m.hyper_pmf(0, Nl, Dmax, nz), ".5f")
r.kv("P(zero found) at D = Dmax + 1", m.hyper_pmf(0, Nl, Dmax + 1, nz), ".5f")
r.kv("sampled share of the lot", nz / Nl, ".4f")
r.line()
r.line("The same result if defects arrive in clusters (beta-binomial)")
rows = []
for icc in (0.0, 0.05, 0.20):
    row = [icc]
    for p in (0.02, 0.05):
        if icc == 0.0:
            row.append(m.accept_prob(nz, 0, p))
        else:
            a_, b_ = m.beta_params(p, icc)
            row.append(m.betabinom_cdf(0, nz, a_, b_))
    rows.append(row)
r.table(["icc", "P(zero) p=0.02", "P(zero) p=0.05"], rows, [".2f", ".4f", ".4f"])
if MAIN:
    r.save(c.out("we5"))

# ====================================================================== WE 62-6  spares from the chain
r = Report()
SR = c.SR
r.line("WE 62-6: a spare ordered from the same vendor (A-1220, A-1234)")
# [start: we6]
names = ["award", "manufacture", "fat", "ship", "receive"]
dur = {t[0]: t[1] for t in TASKS}
L_days = sum(dur[x] for x in names)
L = L_days / 365.0
mu = SR["n_units"] * SR["lam_per_year"] * L
def S_for(mu, target):
    k, acc = 0, 0.0
    while True:
        acc += m.pois_pmf(k, mu)
        k += 1
        if acc >= target:
            return k
# [end: we6]
r.kv("repeat-order lead time (sum of 5 activities)", L_days, ".0f", "d")
r.kv("in years", L, ".5f", "a")
r.kv("mean failures in that time", mu, ".5f")
r.kv("spares for 0.95", S_for(mu, SR["target"]))
r.kv("spares for 0.99", S_for(mu, SR["target_hi"]))
r.line()
rows = []
for k in range(0, 6):
    rows.append([k, m.pois_pmf(k, mu), m.pois_cdf(k, mu)])
r.table(["k", "P(K = k)", "P(K <= k)"], rows, [".0f", ".5f", ".5f"])
r.line()
r.line("What if the lead time is the full chain from the tender (spec to receive)?")
L2 = sum(dur[x] for x in ("spec", "tender", "eval", "award", "vdesign", "vdata_ok", "manufacture", "fat", "ship", "receive")) / 365.0
mu2 = SR["n_units"] * SR["lam_per_year"] * L2
r.kv("lead time", L2 * 365, ".0f", "d")
r.kv("mean failures", mu2, ".4f")
r.kv("spares for 0.95", S_for(mu2, SR["target"]))
r.kv("spares for 0.99", S_for(mu2, SR["target_hi"]))
r.line()
r.line("Value of the second spare (empty-shelf failures per year)")
p_empty_1 = 1 - m.pois_cdf(0, mu)
p_empty_2 = 1 - m.pois_cdf(1, mu)
r.kv("P(shelf empty) with 1 spare", p_empty_1, ".5f")
r.kv("P(shelf empty) with 2 spares", p_empty_2, ".5f")
r.kv("expected failures per year", SR["n_units"] * SR["lam_per_year"], ".3f")
r.kv("empty-shelf failures per year, 1 spare", SR["n_units"] * SR["lam_per_year"] * p_empty_1, ".4f")
r.kv("empty-shelf failures per year, 2 spares", SR["n_units"] * SR["lam_per_year"] * p_empty_2, ".4f")
r.kv("empty-shelf failures avoided per year by the 2nd", (p_empty_1 - p_empty_2) * SR["n_units"] * SR["lam_per_year"], ".4f")
if MAIN:
    r.save(c.out("we6"))
