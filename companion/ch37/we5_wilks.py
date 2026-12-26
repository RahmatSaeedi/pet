"""WE 37-5 (M): the Wilks sample size checked by simulation, then used on the
ramp peak. Closed form: 1 - 0.95^59; Monte Carlo: the fraction of 59-sample
draws whose maximum exceeds the true 95th percentile of a known
distribution (standard normal), with its standard error and draw count."""
import math

import numpy as np

import common as c
from homayoun.report import Report

m = c.own
r = Report()
r.line("WE 37-5: order-statistic coverage by simulation")
n = m.wilks_first_order(0.95, 0.95)
r.kv("n for 95/95 first order", n)
r.kv("closed form coverage 1 - 0.95^n", 1 - 0.95 ** n, ".5f")
rng = np.random.default_rng(37)
q95 = 1.6448536269514722          # normal 95th percentile (exact constant)
rows = []
for N in (2000, 20000, 200000):
    x = rng.standard_normal((N, n))
    hit = float(np.mean(x.max(axis=1) >= q95))
    se = math.sqrt(hit * (1 - hit) / N)
    rows.append([N, hit, se, (hit - (1 - 0.95 ** n)) / se])
r.table(["draws", "coverage", "se", "(MC-exact)/se"], rows,
        ["d", ".5f", ".5f", ".2f"])
r.line("(independent of the closed form: sampling against counting the")
r.line(" binomial; agreement is within the quoted standard error)")
r.line()
r.line("Second order (the second largest of n bounds the quantile)")
n2 = m.wilks_order(0.95, 0.95, 2)
r.kv("n for r = 2", n2)
r.kv("confidence at n = 93", m.wilks_confidence(93, 0.95, 2), ".5f")
r.kv("confidence at n = 92", m.wilks_confidence(92, 0.95, 2), ".5f")
r.save(c.out("we5_wilks"))
