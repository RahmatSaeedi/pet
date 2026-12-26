r"""Lessons c-stoch and c-common: random lead times, the probability that a whole package is in by a
date, and what one shared cause does to it (A-1222, A-1223).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_stoch.py"""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
ITEMS = c.ITEMS
T0 = c.DL["due_days"]
q, D = c.CC["q_shock"], c.CC["shock_days"]

# ---------------------------------------------------------------------- c-stoch
r = Report()
r.line("Six items with lognormal lead times, due date T = %.0f d (A-1222)" % T0)
# [start: pall]
def p_all_by(items, T):
    p = 1.0
    for name, med, s in items:
        p *= m.lognorm_cdf(T, med, s)
    return p
# [end: pall]
rows = []
for name, med, s in ITEMS:
    z = (math.log(T0) - math.log(med)) / s
    rows.append([name, med, s, z, m.lognorm_cdf(T0, med, s), med * math.exp(0.5 * s * s)])
r.table(["item", "median d", "log-sd", "z at T", "P(in by T)", "mean d"], rows,
        ["", ".0f", ".2f", ".3f", ".5f", ".1f"])
r.line()
r.kv("P(all six by T), independent", p_all_by(ITEMS, T0), ".5f")
r.kv("lowest single item probability", min(x[4] for x in rows), ".5f")
r.kv("1 - sum of the failure probabilities", 1 - sum(1 - x[4] for x in rows), ".5f")
r.line()
r.line("Package probability against the date (independent items)")
rows = []
for T in c.DL["T_grid"]:
    rows.append([T] + [m.lognorm_cdf(T, med, s) for _, med, s in ITEMS][3:] + [p_all_by(ITEMS, T)])
r.table(["T d", "D", "E", "F", "all six"], rows, [".0f", ".4f", ".4f", ".4f", ".4f"])
r.line()
# the date by which the whole package is in with probability 0.90 and 0.95
for target in (0.90, 0.95):
    Tq = m.solve_bisect(lambda T: p_all_by(ITEMS, T) - target, 50.0, 1000.0)
    solo = [m.solve_bisect(lambda T: m.lognorm_cdf(T, med, s) - target, 10.0, 2000.0)
            for _, med, s in ITEMS]
    r.kv(f"date for P = {target:.2f}, whole package", Tq, ".1f", "d")
    r.kv(f"  slowest single item alone at {target:.2f}", max(solo), ".1f", "d")
r.line()
# merge effect of two parallel items: the expected maximum exceeds each expected value
rnd = random.Random(62)
nsim = 100000
mx = mx2 = 0.0
sx = [0.0, 0.0]
sx2 = 0.0
for _ in range(nsim):
    a = 180.0 * math.exp(0.25 * rnd.gauss(0, 1))
    b = 180.0 * math.exp(0.25 * rnd.gauss(0, 1))
    mx += max(a, b)
    mx2 += max(a, b) ** 2
    sx[0] += a
    sx2 += a * a
    sx[1] += b
def se_of(s1, s2, n):
    mean = s1 / n
    return math.sqrt((s2 / n - mean * mean) / (n - 1))
sE = 0.25
exact1 = 180.0 * math.exp(0.5 * sE ** 2)
exact_max = 2 * exact1 * m.Phi(sE / math.sqrt(2))
se1, sem = se_of(sx[0], sx2, nsim), se_of(mx, mx2, nsim)
r.line("Two parallel items, both median 180 d, log-sd 0.25 (merge effect)")
r.kv("histories n", nsim)
r.kv("mean of item 1", sx[0] / nsim, ".2f", "d")
r.kv("standard error of that mean", se1, ".2f", "d")
r.kv("exact mean of one item", exact1, ".2f", "d")
r.kv("mean of the later of the two", mx / nsim, ".2f", "d")
r.kv("standard error of that mean", sem, ".2f", "d")
r.kv("exact: 2 d e^(s^2/2) Phi(s/sqrt 2)", exact_max, ".2f", "d")
r.kv("difference in standard errors", (mx / nsim - exact_max) / sem, ".2f")
r.kv("later minus one item, exact", exact_max - exact1, ".2f", "d")
if MAIN:
    r.save(c.out("l_stoch"))
if MAIN:
    c.publish(p_all_indep_T0=p_all_by(ITEMS, T0))

# ---------------------------------------------------------------------- c-common
r = Report()
r.line("One shared delay: q = %.2f, D = %.0f d added to EVERY item (A-1223)" % (q, D))
# [start: mixture]
def p_all_shared(items, T, q, D):
    ok_no_shock = p_all_by(items, T)
    ok_shock = p_all_by(items, T - D)
    return (1 - q) * ok_no_shock + q * ok_shock
# [end: mixture]
rows = []
for T in c.DL["T_grid"]:
    marg = [m.marginal_cdf(it, T, q, D) for it in ITEMS]
    lo, hi = m.frechet_bounds(marg)
    prod = 1.0
    for x in marg:
        prod *= x
    rows.append([T, p_all_by(ITEMS, T), prod, p_all_shared(ITEMS, T, q, D), lo, hi])
r.table(["T d", "no shock", "product", "joint", "Frechet lo", "Frechet hi"], rows,
        [".0f", ".4f", ".4f", ".4f", ".4f", ".4f"])
r.line("  product = product of the MARGINAL probabilities (shock included in each)")
r.line()
T = T0
pj, pp = p_all_shared(ITEMS, T, q, D), m.p_all_product_of_marginals(ITEMS, T, q, D)
r.kv("at T = 260 d: joint P(all in)", pj, ".5f")
r.kv("product of marginals", pp, ".5f")
r.kv("joint minus product", pj - pp, ".5f")
r.kv("joint over product", pj / pp, ".4f")
r.line()
pm_c = m.late_count_pmf_common(ITEMS, T, q, D)
pm_i = m.late_count_pmf_indep(ITEMS, T, q, D)
rows = [[k, pm_c[k], pm_i[k], (pm_c[k] / pm_i[k] if pm_i[k] > 0 else 0.0)] for k in range(7)]
r.line("Number of items LATE at T = 260 d: shared shock against independence")
r.table(["late k", "P joint", "P product", "ratio"], rows, [".0f", ".3e", ".3e", ".3f"])
mean_c = sum(k * p for k, p in enumerate(pm_c))
mean_i = sum(k * p for k, p in enumerate(pm_i))
var_c = sum((k - mean_c) ** 2 * p for k, p in enumerate(pm_c))
var_i = sum((k - mean_i) ** 2 * p for k, p in enumerate(pm_i))
r.kv("mean number late, joint", mean_c, ".5f")
r.kv("mean number late, independent marginals", mean_i, ".5f")
r.kv("variance of the number late, joint", var_c, ".5f")
r.kv("variance, independent marginals", var_i, ".5f")
# the covariance identity of the lesson, summed over every pair of items
deltas = [m.lognorm_cdf(T, med, s) - m.lognorm_cdf(T - D, med, s) for _, med, s in ITEMS]
pair_sum = sum(deltas[i] * deltas[j] for i in range(len(deltas)) for j in range(i + 1, len(deltas)))
extra = 2.0 * q * (1.0 - q) * pair_sum
r.kv("sum over pairs of (a_i - b_i)(a_j - b_j)", pair_sum, ".5f")
r.kv("2 q (1-q) times that sum", extra, ".5f")
r.kv("variance joint minus independent", var_c - var_i, ".5f")
r.kv("difference of the two lines above", extra - (var_c - var_i), ".2e")
r.kv("P(two or more late), joint", sum(pm_c[2:]), ".5f")
r.kv("P(two or more late), independent", sum(pm_i[2:]), ".5f")
r.kv("P(three or more late), joint", sum(pm_c[3:]), ".5f")
r.kv("P(three or more late), independent", sum(pm_i[3:]), ".5f")
r.line()
r.line("Probability of a shock q against the package probability at T = 260 d")
rows = []
for qq in c.CC["q_grid"]:
    marg = [m.marginal_cdf(it, T, qq, D) for it in ITEMS]
    prod = 1.0
    for x in marg:
        prod *= x
    rows.append([qq, p_all_shared(ITEMS, T, qq, D), prod])
r.table(["q", "joint", "product"], rows, [".2f", ".5f", ".5f"])
r.line()
# Monte Carlo of the shared-shock model: n and the standard error of THIS estimator
n_mc = int(c.CC["mc_n"])
rnd = random.Random(int(c.CC["mc_seed"]))
# [start: mc]
hits = 0
for _ in range(n_mc):
    shift = D if rnd.random() < q else 0.0
    ok = True
    for _, med, s in ITEMS:
        if med * math.exp(s * rnd.gauss(0.0, 1.0)) + shift > T:
            ok = False
    hits += ok
# [end: mc]
p_hat = hits / n_mc
se = math.sqrt(p_hat * (1 - p_hat) / n_mc)
r.line("Monte Carlo of the shared-shock model (draws of every item and of the shock)")
r.kv("histories n", n_mc)
r.kv("estimate of P(all in by T)", p_hat, ".5f")
r.kv("standard error of that estimate", se, ".5f")
r.kv("exact mixture value", pj, ".5f")
r.kv("difference in standard errors", (p_hat - pj) / se, ".2f")
if MAIN:
    r.save(c.out("l_common"))
if MAIN:
    c.publish(p_all_joint_T0=pj, p_all_prod_marg_T0=pp, common_mc_hat=p_hat, common_mc_se=se,
              common_mc_n=n_mc, late2_joint=sum(pm_c[2:]), late2_indep=sum(pm_i[2:]),
              late3_joint=sum(pm_c[3:]), late3_indep=sum(pm_i[3:]), var_late_joint=var_c,
              var_late_indep=var_i)
