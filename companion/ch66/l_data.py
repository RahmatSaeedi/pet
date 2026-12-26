r"""Lesson m-data: failure data: exposure bookkeeping, the rate and its interval, pooling populations with
different rates, and the Chapter 38 gamma update (A-1315).  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
RD, B = c.RD, c.BAYES
S, Y, HPY, F = int(RD["systems"]), RD["years"], RD["hours_per_year"], int(RD["failures"])
conf = RD["conf"]
r = Report()
r.line("A small failure record (A-1315, invented for the lesson)")
T = S * Y * HPY
r.kv("systems", S)
r.kv("years observed each", Y, ".1f")
r.kv("operating hours per year", HPY, ".0f")
r.kv("total exposure  T = S Y h", T, ".0f", "h")
r.kv("failures", F)
lam = m.mle_rate(F, T)
r.kv("point rate  n/T", lam, ".3e", "per h")
lo, hi = m.chi2_lower(F, T, conf), m.chi2_upper(F, T, conf)
r.kv("one-sided %.0f %% upper bound" % (conf * 100), hi, ".3e", "per h")
r.kv("one-sided %.0f %% lower bound" % (conf * 100), lo, ".3e", "per h")
r.kv("upper bound / point", hi / lam, ".2f")
r.kv("lower bound / point", lo / lam, ".2f")
r.line()
r.line("The same record with zero failures")
for n in (0, 1, 2, 3, 5, 10):
    r.kv("n = %d: upper bound x T" % n, m.chi2_upper(n, T, conf) * T, ".3f")
r.line()
# [start: coverage]
def coverage(true_rate, T, conf, n_trials, rnd):
    """fraction of trials whose upper bound lies above the true rate."""
    hit = 0
    for _ in range(n_trials):
        n, t = 0, rnd.expovariate(true_rate)
        while t < T:
            n += 1
            t += rnd.expovariate(true_rate)
        hit += m.chi2_upper(n, T, conf) >= true_rate
    return hit / n_trials
# [end: coverage]
rnd = random.Random(int(RD["mc_seed"]))
NT = int(RD["mc_n"])
true_rate = 6.0e-5
cov = coverage(true_rate, T, conf, NT, rnd)
se_cov = math.sqrt(cov * (1 - cov) / NT)
r.line("Does the interval do what it says?  Simulated records, true rate %.1e" % true_rate)
r.kv("nominal coverage", conf, ".3f")
r.kv("simulated coverage", cov, ".4f")
r.kv("se of the coverage  sqrt(p(1-p)/N)", se_cov, ".4f")
r.kv("records simulated", NT)
r.line()
r.line("Pooling two populations with different rates")
sub = RD["subpops"]
n_each = [s_[0] for s_ in sub]
rates = [s_[1] for s_ in sub]
r.table(["population", "systems", "true rate"], [[i + 1, n_each[i], rates[i]] for i in range(2)], [".0f", ".0f", ".1e"])
Tp = [n * Y * HPY for n in n_each]
lam_pool = sum(n * rt for n, rt in zip(n_each, rates)) / sum(n_each)
r.kv("exposure of each population", Tp[0], ".0f", "h")
r.kv("pooled true rate (exposure weighted)", lam_pool, ".2e", "per h")
est_pool = []
ub_pool = []
est_split = [[], []]
for _ in range(NT):
    ns = []
    for T_i, rt in zip(Tp, rates):
        n, t = 0, rnd.expovariate(rt)
        while t < T_i:
            n += 1
            t += rnd.expovariate(rt)
        ns.append(n)
    est_pool.append(m.mle_rate(sum(ns), sum(Tp)))
    ub_pool.append(m.chi2_upper(sum(ns), sum(Tp), conf))
    for i in (0, 1):
        est_split[i].append(m.mle_rate(ns[i], Tp[i]))
def mean_se(x):
    mu = sum(x) / len(x)
    return mu, math.sqrt(sum((v - mu) ** 2 for v in x) / (len(x) - 1) / len(x))
mp, sp = mean_se(est_pool)
r.kv("mean of pooled estimates", mp, ".3e", "per h")
r.kv("se of that mean", sp, ".1e", "per h")
for i in (0, 1):
    mi, si = mean_se(est_split[i])
    r.kv("mean of split estimate %d (true %.1e)" % (i + 1, rates[i]), mi, ".3e", "per h")
    r.kv("se of that mean", si, ".1e", "per h")
r.kv("records simulated", NT)
r.line("Does the pooled %.0f %% upper bound cover each population's own rate?" % (conf * 100))
for i in (0, 1):
    pc = sum(1 for u in ub_pool if u >= rates[i]) / NT
    r.kv("coverage of population %d (true %.1e)" % (i + 1, rates[i]), pc, ".4f")
    r.kv("se  sqrt(p(1-p)/N)", math.sqrt(pc * (1 - pc) / NT), ".4f")
cov_pop = [sum(1 for u in ub_pool if u >= rt) / NT for rt in rates]
r.line()
r.line("The Chapter 38 gamma update on the same record")
al0 = B["prior_alpha"]
be0 = al0 / B["prior_mean_per_h"]
r.kv("prior shape alpha (Chapter 38)", al0, ".2f")
r.kv("prior rate beta = alpha / mean", be0, ".0f", "h")
al1, be1 = c.m38.gamma_update(al0, be0, F, T)
r.kv("posterior shape", al1, ".2f")
r.kv("posterior rate", be1, ".0f", "h")
r.kv("posterior mean", al1 / be1, ".3e", "per h")
r.kv("posterior 95th percentile", c.m38.gamma_ppf(0.95, al1, be1), ".3e", "per h")
r.kv("weight of the data  T / (T + beta)", T / (T + be0), ".3f")
r.line()
r.line("Like for like: the same %.0f %% level on both routes" % (conf * 100))
post_q = c.m38.gamma_ppf(conf, al1, be1)
r.kv("posterior %.0f th percentile" % (conf * 100), post_q, ".4e", "per h")
r.kv("frequentist upper bound at the same level", hi, ".4e", "per h")
r.kv("frequentist / Bayesian at that level", hi / post_q, ".3f")
r.kv("the frequentist bound higher by (base: Bayesian)", hi / post_q - 1, ".3f")
if MAIN:
    r.save(c.out("l_data"))
c.publish(data_T=T, data_lam=lam, data_hi=hi, data_lo=lo, data_cov=cov, data_cov_se=se_cov,
          data_pool_mean=mp, data_pool_se=sp, data_pool_true=lam_pool, data_post_mean=al1 / be1,
          data_post_q90=post_q, data_post_ratio=hi / post_q, data_cov_pop1=cov_pop[0], data_cov_pop2=cov_pop[1])
