"""WE 38-6 (N): Monte Carlo propagation through the cut sets of both trees as
a function of the sample count (convergence estimate, not run to run)."""
import math
import numpy as np
import common as c
import model as m
from homayoun.report import Report

mcs = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP)
p = c.dhr_p()
efs = {e: (c.UNC["ef_hep"] if e in ("OPER", "MAKEUP") or e.startswith("CCF")
           else (1.0 if e == "NOREC" else c.UNC["ef_component"]))
       for cs in mcs for e in cs}
point = m.rare_event(mcs, p)
r = Report()
r.kv("point estimate (means in)", point, ".4e")
r.line()
# [start: converge]
rows = []
for n in (1000, 10000, 100000, 1000000):
    x = m.mc_rare_event(mcs, p, efs, n, c.rng(10 + int(math.log10(n))))
    mean, se, q5, q50, q95 = m.summarize(x)
    rows.append([n, mean, se, se / mean, q95 / q5])
# [end: converge]
r.table(["N", "mean", "std error", "se/mean", "q95/q05"], rows,
        [".0f", ".4e", ".2e", ".4f", ".1f"])
sd1 = rows[-1][2] * math.sqrt(rows[-1][0])
r.line()
r.kv("per-sample standard deviation (largest N)", sd1, ".3e")
r.kv("N for se/mean = 1 % (estimate sd/(0.01 mean))^2",
     (sd1 / (0.01 * point)) ** 2, ".3g")
r.kv("N for se/mean = 0.1 %", (sd1 / (0.001 * point)) ** 2, ".3g")
r.save(c.out("we6"))
