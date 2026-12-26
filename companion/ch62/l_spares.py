r"""Lessons h-spares and h-batch: how many spares, and what a common cause does to the answer
(A-1234).  Uses the constant-failure-rate / Poisson-demand basis that Chapter 66 will own (U-615).
Raw strings only.  Run from the project root:  python -X utf8 companion/ch62/l_spares.py"""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
SR = c.SR
n, lam, L, Th = SR["n_units"], SR["lam_per_year"], SR["lead_years"], SR["horizon_years"]
tgt, tgt_hi = SR["target"], SR["target_hi"]
mu = n * lam * L

# ---------------------------------------------------------------------- h-spares
r = Report()
r.line("Spares for n identical units with a constant failure rate (A-1234)")
r.kv("units n", n)
r.kv("failure rate per unit lambda", lam, ".3f", "per year (MTBF %.2f a)" % (1 / lam))
r.kv("replenishment lead time L", L, ".2f", "a")
r.kv("mean failures during one lead time, mu = n lambda L", mu, ".4f")
r.line()
# [start: pois]
def pois_pmf(k, mu):
    return math.exp(-mu + k * math.log(mu) - math.lgamma(k + 1))
def stock_ok(S, mu):
    """P(a failure finds a spare on the shelf): S spares, one reorder each."""
    return sum(pois_pmf(k, mu) for k in range(S))
# [end: pois]
rows = []
for S in SR["s_grid"]:
    ok = stock_ok(S, mu) if S > 0 else 0.0
    rows.append([S, pois_pmf(S, mu), ok, 1 - ok])
r.table(["S spares", "P(K = S)", "P(K < S)", "P(shelf empty)"], rows, [".0f", ".5f", ".5f", ".5f"])
r.line("  K: number of failures in the last lead time, Poisson with mean mu")
r.line()
def S_for(mu_, target):
    for S in range(1, 200):
        if stock_ok(S, mu_) >= target:
            return S
S95, S99 = S_for(mu, tgt), S_for(mu, tgt_hi)
r.kv("spares for 0.95", S95)
r.kv("spares for 0.99", S99)
r.kv("check: P(K < S) at the 0.95 answer", stock_ok(S95, mu), ".5f")
r.kv("check: P(K < S) one spare fewer", stock_ok(S95 - 1, mu), ".5f")
r.line()
r.line("The answer against the lead time and the failure rate (target 0.95)")
rows = []
for LL_ in (0.25, 0.5, 0.75, 1.5, 3.0):
    mm = n * lam * LL_
    rows.append([LL_, mm, S_for(mm, tgt), S_for(mm, tgt_hi)])
r.table(["L a", "mu", "S at 0.95", "S at 0.99"], rows, [".2f", ".3f", ".0f", ".0f"])
rows = []
for f_ in (0.5, 0.75, 1.0, 1.5, 2.0):
    mm = n * lam * f_ * L
    rows.append([lam * f_, mm, S_for(mm, tgt), S_for(mm, tgt_hi)])
r.table(["lambda /a", "mu", "S at 0.95", "S at 0.99"], rows, [".3f", ".3f", ".0f", ".0f"])
r.line()
# a cross-check by simulating the stock itself, not by the Poisson formula
R_, F_ = 400, 2000
rnd = random.Random(int(c.WI["mc_seed"]))
# [start: sim]
def simulate(S, rate, L, nfail, rnd):
    t, arrivals, empty = 0.0, [], 0
    for _ in range(nfail):
        t += rnd.expovariate(rate)
        arrivals = [a for a in arrivals if a > t]       # orders not yet delivered
        if len(arrivals) >= S:
            empty += 1                                  # shelf empty at this failure
        arrivals.append(t + L)
    return empty / nfail
# [end: sim]
r.line("Simulation of the stock: %d runs of %d failures, start with no orders" % (R_, F_))
rows = []
sim_res = {}
for S in (1, 2, 3, 4):
    vals = [simulate(S, n * lam, L, F_, rnd) for _ in range(R_)]
    mean = sum(vals) / R_
    sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (R_ - 1))
    se = sd / math.sqrt(R_)
    exact = 1 - stock_ok(S, mu)
    sim_res[S] = (mean, se, exact)
    rows.append([S, mean, se, exact, (mean - exact) / se])
r.table(["S", "simulated", "se", "Poisson", "diff / se"], rows, [".0f", ".5f", ".5f", ".5f", ".2f"])
r.kv("runs R", R_)
r.kv("failures per run", F_)
r.line()
r.line("Without any replenishment over the horizon (spares must last Th years)")
muT = n * lam * Th
rows = []
for q_ in (0.5, 0.9, 0.95, 0.99):
    s_need = m.min_spares(muT, q_)
    rows.append([q_, s_need, m.pois_cdf(s_need, muT)])
r.table(["target", "spares", "P(N <= spares)"], rows, [".2f", ".0f", ".5f"])
r.kv("expected failures over the horizon n lambda T", muT, ".3f")
if MAIN:
    r.save(c.out("l_spares"))
c.publish(mu_spares=mu, S95=S95, S99=S99, stock_ok_S3=stock_ok(3, mu), sim_n_runs=R_,
          sim_fail_per_run=F_, sim_S2_mean=sim_res[2][0], sim_S2_se=sim_res[2][1],
          sim_S2_exact=sim_res[2][2])

# ---------------------------------------------------------------------- h-batch
r = Report()
pb, m_b = SR["p_batch_per_year"], SR["batch_size"]
mu1, mub = n * lam * L, pb * L
r.line("A common cause: batch events that fail several units at once (A-1234)")
r.kv("single failures: mean in a lead time", mu1, ".4f")
r.kv("batch events per year", pb, ".3f")
r.kv("units failed per batch", m_b)
r.kv("batch events in a lead time (mean)", mub, ".4f")
mean_tot = mu1 + m_b * mub
r.kv("mean units failed in a lead time", mean_tot, ".4f")
r.kv("share of all failures that come in batches", m_b * mub / mean_tot, ".4f")
r.line()
# [start: compound]
pmf = m.compound_pmf(mu1, mub, m_b, kmax=60)
def ok_batch(S):
    return sum(pmf[:S])
# [end: compound]
rows = []
for S in SR["s_grid"][1:]:
    rows.append([S, stock_ok(S, mean_tot), ok_batch(S), 1 - ok_batch(S), (1 - ok_batch(S)) / (1 - stock_ok(S, mean_tot))])
r.table(["S", "Poisson same mean", "with batches", "P(empty)", "ratio of P(empty)"], rows,
        [".0f", ".5f", ".5f", ".5f", ".2f"])
r.line()
def S_from(pm, target):
    for S in range(1, len(pm)):
        if sum(pm[:S]) >= target:
            return S
def S_pmf(target):
    return S_from(pmf, target)
r.kv("spares for 0.95, Poisson of the same mean", S_for(mean_tot, tgt))
r.kv("spares for 0.95, with batches", S_pmf(tgt))
r.kv("spares for 0.99, Poisson of the same mean", S_for(mean_tot, tgt_hi))
r.kv("spares for 0.99, with batches", S_pmf(tgt_hi))
r.line()
r.line("The mean and the variance of the units failed in a lead time")
var_batch = mu1 + m_b * m_b * mub
r.kv("mean (both models)", mean_tot, ".5f")
r.kv("variance, Poisson of the same mean", mean_tot, ".5f")
r.kv("variance with batches: mu1 + m^2 mu_b", var_batch, ".5f")
mean_pmf = sum(k * p for k, p in enumerate(pmf))
var_pmf = sum((k - mean_pmf) ** 2 * p for k, p in enumerate(pmf))
r.kv("variance summed from the pmf", var_pmf, ".5f")
r.kv("ratio variance / mean", var_batch / mean_tot, ".4f")
r.line()
r.line("The batch share grown: batch events per year against spares for 0.95")
rows = []
for pbb in (0.0, 0.02, 0.05, 0.1, 0.2):
    pm = m.compound_pmf(mu1, pbb * L, m_b, kmax=80)
    rows.append([pbb, mu1 + m_b * pbb * L, S_from(pm, tgt), S_from(pm, tgt_hi)])
r.table(["batch /a", "mean units", "S at 0.95", "S at 0.99"], rows, [".2f", ".4f", ".0f", ".0f"])
if MAIN:
    r.save(c.out("l_batch"))
c.publish(mean_tot=mean_tot, var_batch=var_batch, var_pmf=var_pmf, S95_batch=S_pmf(tgt),
          S95_pois_same=S_for(mean_tot, tgt))
