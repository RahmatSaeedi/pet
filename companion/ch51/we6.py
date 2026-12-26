"""WE 51-6: an in-place leak test: counts, detection limit and the measurable penetration (A-1019, tag c)."""
import math

import numpy as np

import common as c
from homayoun.report import Report

W = c.R("we51")
flow = W["test_flow_L_min"] * 1000.0 / 60.0
t, Cup, bg = W["test_time_s"], W["test_upstream_per_cm3"], W["test_background_per_s"]
r = Report()
# [start: solve]
Nup = Cup * flow * t
B = bg * t
L_D = 2.71 + 4.65 * math.sqrt(B)
P_min = L_D / Nup
def rel_sd(P):
    N = P * Nup
    return 1.0 / math.sqrt(N)
# [end: solve]
rng = np.random.default_rng(51006)
P_true = 1.0e-4
n = 2_000_000
N_exp = P_true * Nup
draws = rng.poisson(N_exp, n)
rel_sd_mc = draws.std(ddof=1) / draws.mean()
se_rel = rel_sd_mc / math.sqrt(2.0 * (n - 1))   # standard error of the sample relative sd
r.kv("sample flow", flow, ".3f", "cm3/s")
r.kv("upstream counts in one count time", Nup, ".4e")
r.kv("background counts B", B, ".2f")
r.kv("critical level 2.33 sqrt(B)", 2.33 * math.sqrt(B), ".3f")
r.kv("detection limit L_D", L_D, ".3f")
r.kv("smallest measurable penetration", P_min, ".3e")
r.kv("largest measurable DF", 1.0 / P_min, ".3e")
r.kv("expected counts at P = 1e-4", N_exp, ".2f")
r.kv("relative sd, formula 1/sqrt(N)", rel_sd(P_true), ".5f")
r.kv("relative sd, sampled Poisson", rel_sd_mc, ".5f")
r.kv("standard error of the sampled sd", se_rel, ".2e")
r.kv("sampled minus formula, in standard errors", (rel_sd_mc - rel_sd(P_true)) / (se_rel), "+.3f")
r.kv("histories n", n, ".3e")
r.kv("penetration of a bed with DF 800 and bypass 5e-4", 5e-4 + (1 - 5e-4) / 800.0, ".4e")
r.kv("counts downstream for that penetration", (5e-4 + (1 - 5e-4) / 800.0) * Nup, ".2f")
r.kv("count time that halves the relative sd at P = 1e-4", 4.0 * t, ".0f", "s")
r.save(c.out("we6"))
c.publish(we6_Nup=Nup, we6_LD=L_D, we6_Pmin=P_min, we6_sd_mc=rel_sd_mc, we6_sd_f=rel_sd(P_true), we6_sd_se=se_rel, we6_n=n)
