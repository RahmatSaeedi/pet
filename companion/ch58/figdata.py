r"""Curves of the Chapter 58 figures: diagrams/data/ch58-*.csv.  Numbers only.  Raw strings only."""
import math

import common as c
import model as m
from homayoun.report import write_csv

lam, D = c.LAM_F, "diagrams/data/ch58-"
YP = c.BL["practical_yield"]

# activity of the running batch, GBq; the drop of the process is drawn at the end of synthesis
rows = []
for t in range(0, 91):
    if t == 35:
        rows.append([t, c.BL["A_eob_MBq"] * m.surv(t, lam) / 1000])
    rows.append([t, c.batch_activity(t) / 1000])
write_csv(D + "line.csv", ["min", "GBq"], rows)

p, q, pc = c.INT["p_per_intervention"], c.INT["q_common"], c.INT["p_common"]
write_csv(D + "steps.csv", ["n", "indep", "always"],
          [[n, 1000 * m.p_any(n, p), 1000 * ((1 - q) * m.p_any(n, p) + q)] for n in range(0, 21)])

I = c.ISO
pabs, ts = I["p_atm_Pa"] + I["p_test_Pa"], 600.0
write_csv(D + "hole.csv", ["mK", "um"],
          [[k, 1e6 * m.hole_diameter(m.leak_equivalent_of_dp(max(I["resolution_Pa"], pabs * k / 1000 / I["T_K"]), pabs, I["V_m3"], ts), I["p_test_Pa"], I["Cd"], I["rho_air_kg_m3"])] for k in range(0, 201, 2)])

write_csv(D + "sample.csv", ["N", "s3", "s10", "s50"],
          [[N, 1 - 0.97 ** N, 1 - 0.9 ** N, 1 - 0.5 ** N] for N in range(1, 101)])

write_csv(D + "zero.csv", ["n", "bound"], [[10 ** (i / 25), 100 * m.zero_failure_bound(10 ** (i / 25), 0.05)] for i in range(0, 88)])

A = c.batch_activity(c.T_DISP) * 1e6 * c.QCC["sample_mL"] / c.BL["vial_mL"]
li = m.LN2 / (c.QCC["T_half_imp_d"] * 1440)
write_csv(D + "counter.csv", ["h", "lgA", "lgI"],
          [[h / 2, math.log10(A * m.surv(30 * h, lam)), math.log10(A * c.QCC["rho0_impurity"] * m.surv(30 * h, li))] for h in range(0, 81)])

w, s, L = m.wait_cost(lam, 15), c.REL["s_detect"], c.REL["loss_ratio"]
write_csv(D + "release.csv", ["p", "go", "wait"], [[i / 10, i / 1000 * L / 10, w + (1 - s) * i / 1000 * L / 10] for i in range(0, 31)])

Z = c.DSP
v = m.withdrawal_volumes(5000, 10, 200, lam, 20, 8, 10)
write_csv(D + "portions.csv", ["i", "mL"], [[i + 1, x] for i, x in enumerate(v)])

write_csv(D + "people.csv", ["t", "C"],
          [[t / 2, 1.3333 * (1 - math.exp(-t / 4)) if t <= 24 else 1.3333 * (1 - math.exp(-6)) * math.exp(-(t - 24) / 4)] for t in range(0, 49)])
write_csv(D + "air.csv", ["V", "p"], [[i / 10, 1 - math.exp(-i / 10)] for i in range(0, 61)])
k0 = m.kerma_rate(c.GAMMA_F18, c.LBG["A_store_MBq"], 1.0) * c.LBG["T_wall"]
write_csv(D + "lab.csv", ["x", "lgK"], [[x / 2, math.log10(k0 / (x / 2) ** 2)] for x in range(2, 41)])
print("figure data written")
