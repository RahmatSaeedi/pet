"""Lesson c-sample: how many evaluators; the Chapman estimate of what is left."""
import math

import common as c
import model as m
from homayoun.report import Report

V = c.R("vv_sampling")
p, conf = V["p_single"], V["confidence"]
r = Report()
r.line("k   P(found) homogeneous p=0.30   P(found) mixed p_j")
mix = [0.05, 0.15, 0.30, 0.60, 0.60]    # mean 0.34
pm = sum(mix) / len(mix)
for k in (1, 2, 3, 5, 8, 9, 10, 15):
    hom = m.p_found(p, k)
    het = sum(m.p_found(q, k) for q in mix) / len(mix)
    r.line(f"{k:2d}  {hom:10.4f}                 {het:10.4f}")
r.line()
r.kv("k for 95 % at p = 0.30", m.k_needed(p, conf))
r.kv("same, exact real number", math.log(1 - conf) / math.log(1 - p), ".3f")
r.kv("k for 95 % at p = 0.05", m.k_needed(0.05, conf))
r.kv("mean of the mixed set", pm, ".3f")
r.kv("k for 95 % at homogeneous p = 0.34", m.k_needed(pm, conf))
het95 = next(k for k in range(1, 200)
             if sum(m.p_found(q, k) for q in mix) / len(mix) >= conf)
r.kv("k for 95 % of the mixed set", het95)
r.line()
n1, n2, ov = V["n1"], V["n2"], V["overlap"]
nh, var = m.chapman(n1, n2, ov)
r.kv("distinct problems found", n1 + n2 - ov)
r.kv("Lincoln-Petersen n1 n2 / m", n1 * n2 / ov, ".3f")
r.kv("Chapman estimate of all problems", nh, ".3f")
r.kv("estimated variance", var, ".3f")
r.kv("standard deviation", math.sqrt(var), ".3f")
r.kv("estimated still undiscovered", nh - (n1 + n2 - ov), ".3f")
r.line()
N, T, seed = 21, V["trials"], V["seed"]
mean, sd, se = m.chapman_sim(N, 0.55, T, seed)
r.line(f"simulation, N={N} equal p=0.55, {T} trials, seed {seed}")
r.kv("mean of Chapman estimates", mean, ".3f")
r.kv("standard error of that mean", se, ".3f")
r.kv("spread of one estimate", sd, ".3f")
het = [0.1] * 7 + [0.55] * 7 + [0.95] * 7
mean2, sd2, se2 = m.chapman_sim(N, None, T, seed + 1, hetero=het)
r.line("simulation, N=21 with p_j in {0.1, 0.55, 0.95} (7 each)")
r.kv("mean of Chapman estimates", mean2, ".3f")
r.kv("standard error of that mean", se2, ".3f")
r.kv("bias against the true 21", mean2 - N, ".3f")
c.publish(chapman_hat=nh, chapman_sim_mean=mean, chapman_sim_se=se, chapman_sim_n=T,
          chapman_het_mean=mean2, chapman_het_se=se2)
r.save(c.out("l_sample"))
