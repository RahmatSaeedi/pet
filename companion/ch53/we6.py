"""WE 53-6: proof-test interval for 2oo3 against 1oo1 (A-1040, A-1041)."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
lam = c.LAM_DU
# [start: solve]
rows = []
for T in (1095.0, 2190.0, 4380.0, 8760.0, 17520.0):
    one = m.mean_missed_trip_periodic(lam, T, 1, 1)
    two3 = m.mean_missed_trip_periodic(lam, T, 3, 2)
    rows.append([T, one, two3, 3 * (lam * T) ** 2 / 3.0, c.T_TEST / T])
# [end: solve]
r.table(["T (h)", "1oo1 mean", "2oo3 mean", "lam^2 T^2", "test frac"], rows,
        ["g", ".4e", ".4e", ".4e", ".3e"], [8, 11, 11, 11, 10])
r1, r2 = rows[2][2], rows[3][2]
r.kv("2oo3 ratio T=8760 / T=4380", r2 / r1, ".3f")
r.kv("T^2 law would give", 4.0, ".3f")
r.kv("1oo1 optimum sqrt(2 t/lam)", m.t_opt_single(lam, c.T_TEST), ".1f", "h")
rng = np.random.default_rng(5306)
mean, se = m.sample_missed_trip_periodic(lam * 20.0, 4380.0, 3, 2, 400000, rng)
ex = m.mean_missed_trip_periodic(lam * 20.0, 4380.0, 3, 2)
r.kv("check at 20 x lam: exact", ex, ".4e")
r.kv("check at 20 x lam: sampled", mean, ".4e")
r.kv("standard error of the sampled value", se, ".2e")
r.kv("difference in standard errors", (mean - ex) / se, "+.2f")
r.kv("histories", 400000, "d")
for T in (8760.0, 4380.0):
    x = c.LAM_DU * T
    r.kv("T %.0f: 2oo3 hidden part with beta 0.1" % T, 3 * (0.9 * x) ** 2 / 3 + 0.1 * x / 2, ".3e")
r.save(c.out("we6"))
c.publish(we6_ratio=r2 / r1, we6_topt=m.t_opt_single(lam, c.T_TEST), we6_z=(mean - ex) / se)
