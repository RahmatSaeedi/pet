"""Lesson c-factors: design point of a linear Gaussian limit state, and a check by sampling."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report
from statistics import NormalDist

L = c.R("loads")
mu = [L["D_mean_kN"], L["L_mean_kN"], L["W_mean_kN"]]
sd = [L["D_mean_kN"] * L["D_cov"], L["L_sd_kN"], L["W_sd_kN"]]
nm = ["D", "L", "W"]
beta = L["beta_target"]
muR = m.resistance_for_beta(mu, sd, beta, L["R_cov"])
sdR = L["R_cov"] * muR
Ss, Rs, aS, aR = m.design_point(mu, sd, muR, sdR, beta)
r = Report()
r.kv("mean resistance for beta = 3", muR, ".3f", "kN")
r.kv("sd of resistance", sdR, ".3f", "kN")
r.kv("sd of total load", math.sqrt(sum(s * s for s in sd)), ".3f", "kN")
r.line()
r.line("load   mean    sd   alpha   design   gamma=design/mean")
for i in range(3):
    r.line(f"{nm[i]:<4} {mu[i]:7.2f} {sd[i]:6.2f} {aS[i]:7.4f} {Ss[i]:8.3f} {Ss[i]/mu[i]:10.4f}")
r.line(f"R    {muR:7.2f} {sdR:6.2f} {aR:7.4f} {Rs:8.3f} {Rs/muR:10.4f}")
r.kv("sum of alpha^2 (must be 1)", float(np.sum(aS ** 2) + aR ** 2), ".6f")
r.kv("sum of design loads", float(np.sum(Ss)), ".3f", "kN")
r.kv("design resistance R*", Rs, ".3f", "kN")
r.line()
# stand-alone design: each variable load alone with D, same beta, same R-cov
r.line("stand-alone design values (D + one variable load, same beta, same R COV)")
alone = {}
for i in (1, 2):
    mm_ = [mu[0], mu[i]]
    ss_ = [sd[0], sd[i]]
    mr = m.resistance_for_beta(mm_, ss_, beta, L["R_cov"])
    S2, R2, a2, aR2 = m.design_point(mm_, ss_, mr, L["R_cov"] * mr, beta)
    alone[nm[i]] = S2[1]
    r.line(f"{nm[i]}: design value alone {S2[1]:8.3f}  gamma {S2[1]/mu[i]:.4f}  alpha {a2[1]:.4f}")
naive = Ss[0] + (alone["L"] - mu[1]) + (alone["W"] - mu[2]) + mu[1] + mu[2]
r.kv("D* + alone values of L and W", naive, ".3f", "kN")
r.kv("joint design total", float(np.sum(Ss)), ".3f", "kN")
r.kv("ratio naive / joint", naive / float(np.sum(Ss)), ".4f")
r.line()
# sampling check of the failure probability of a member with mean resistance muR
rng = np.random.default_rng(L["seed"])
n = int(L["n_mc"])
S = sum(rng.normal(mu[i], sd[i], n) for i in range(3))
Rr = rng.normal(muR, sdR, n)
pf = float(np.mean(Rr < S))
se = math.sqrt(pf * (1 - pf) / n)
pex = NormalDist().cdf(-beta)
r.kv("P_f by sampling", pf, ".4e")
r.kv("standard error of that estimate", se, ".2e")
r.kv("n samples", n, "d")
r.kv("P_f = Phi(-beta)", pex, ".4e")
r.kv("difference in standard errors", (pf - pex) / se, "+.2f")
r.save(c.out("l_factor"))
c.publish(muR=muR, gD=Ss[0] / mu[0], gL=Ss[1] / mu[1], gW=Ss[2] / mu[2], aD=aS[0], aL=aS[1], aW=aS[2], aR=aR,
          fac_naive=naive, fac_joint=float(np.sum(Ss)), pf_mc=pf, pf_se=se, pf_exact=pex, Rstar=Rs,
          L_alone=alone["L"], W_alone=alone["W"])
