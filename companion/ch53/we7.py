"""WE 53-7: failure-free demands for a software claim and why they are not
enough (A-1045, toy difficulty function)."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

S = c.SW
r = Report()
# [start: solve]
n = m.failure_free_demands(S["target_pfd"], S["confidence"])
mean, joint, indep = m.eckhardt_lee(S["hard_region_mass"], S["theta_hard"],
                                    S["theta_easy"])
# [end: solve]
r.kv("target pfd, confidence", f"{S['target_pfd']}, {S['confidence']}", "")
r.kv("failure-free demands n", n, "d")
r.kv("hand ln(0.05)/ln(1-p)", math.log(1 - S["confidence"]) / math.log(1 - S["target_pfd"]), ".2f")
r.kv("n x p (rule of three: about 3)", n * S["target_pfd"], ".3f")
r.kv("mean single-version pfd", mean, ".4e")
r.kv("joint pfd of two versions", joint, ".4e")
r.kv("joint if independent mean^2", indep, ".4e")
r.kv("joint / independent", joint / indep, ".2f")
r.kv("variance of theta (E[th^2]-E[th]^2)", joint - indep, ".4e")
rng = np.random.default_rng(5307)
N = 100_000_000
hard = rng.random(N) < S["hard_region_mass"]
th = np.where(hard, S["theta_hard"], S["theta_easy"])
both = (rng.random(N) < th) & (rng.random(N) < th)
pj = float(both.mean())
se = math.sqrt(pj * (1 - pj) / N)
r.kv("sampled joint pfd", pj, ".4e")
r.kv("standard error of the sampled value", se, ".2e")
r.kv("difference in standard errors", (pj - joint) / se, "+.2f")
r.kv("demands sampled", N, "d")
r.line("n demands that would be needed for the JOINT pfd target:")
r.kv("zero-failure n for p = joint pfd", m.failure_free_demands(joint, S["confidence"]), "d")
r.kv("bound in real use if tested on a uniform profile", 8.2 * 1e-3, ".4f")
r.save(c.out("we7"))
c.publish(we7_n=n, we7_joint=joint, we7_ratio=joint / indep, we7_z=(pj - joint) / se, we7_mc=pj, we7_se=se)
