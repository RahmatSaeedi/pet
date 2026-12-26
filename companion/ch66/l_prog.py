r"""Lesson i-prog: an ageing programme: wall-thinning regression with a prediction interval, and coupon
detection (A-1309, A-1310).  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
PG, AG = c.PG, c.AG
rate, sd = PG["rate_mm_a"], PG["meas_sd_mm"]
every, nin = PG["inspect_every_a"], int(PG["n_inspections"])
w0, wmin = AG["tube_nominal_mm"], AG["tube_min_mm"]
rnd = random.Random(int(PG["mc_seed"]))
r = Report()
r.line("Wall thinning of a tube, measured by a noisy gauge (A-1309, A-1310)")
r.kv("nominal wall", w0, ".2f", "mm")
r.kv("minimum allowed wall", wmin, ".2f", "mm")
r.kv("true loss rate", rate, ".3f", "mm per a")
r.kv("gauge sd", sd, ".3f", "mm")
r.kv("true years to the minimum wall", (w0 - wmin) / rate, ".1f", "a")
r.line()
t = [every * i for i in range(nin)]
y = [w0 - rate * ti + rnd.gauss(0, sd) for ti in t]
# [start: ols]
a, b, s2, tb, sxx = m.ols_line(t, y)       # wall = a + b t
# [end: ols]
n = len(t)
r.table(["t a", "wall mm"], [[ti, yi] for ti, yi in zip(t, y)], [".0f", ".3f"])
r.kv("fitted intercept", a, ".4f", "mm")
r.kv("fitted slope", b, ".5f", "mm per a")
r.kv("residual sd", math.sqrt(s2), ".4f", "mm")
se_b = math.sqrt(s2 / sxx)
r.kv("se of slope  s/sqrt(Sxx)", se_b, ".5f", "mm per a")
from scipy.stats import t as tdist
tq = tdist.ppf(0.95, n - 2)
r.kv("t quantile, 90 % two-sided, n-2 df", tq, ".3f")
t_hat = (a - wmin) / -b
r.kv("estimated years to minimum wall", t_hat, ".2f", "a")
def pred_se(x):
    return math.sqrt(s2 * (1 + 1 / n + (x - tb) ** 2 / sxx))
rows = []
for x in (10.0, 20.0, 30.0):
    mid = a + b * x
    rows.append([x, mid, mid - tq * pred_se(x), mid + tq * pred_se(x), w0 - rate * x])
r.table(["t a", "fit mm", "lower90", "upper90", "true mm"], rows, [".0f", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.line("Repeat the whole programme many times: how wide is the estimated life?")
N = int(PG["mc_n"])
est = []
for _ in range(N):
    yy = [w0 - rate * ti + rnd.gauss(0, sd) for ti in t]
    aa, bb, *_ = m.ols_line(t, yy)
    est.append((aa - wmin) / -bb)
mean_e = sum(est) / N
sd_e = math.sqrt(sum((x - mean_e) ** 2 for x in est) / (N - 1))
r.kv("true life", (w0 - wmin) / rate, ".2f", "a")
r.kv("mean estimated life", mean_e, ".2f", "a")
r.kv("se of that mean  sd/sqrt(N)", sd_e / math.sqrt(N), ".3f", "a")
r.kv("sd of one estimate", sd_e, ".2f", "a")
r.kv("programmes simulated", N)
lo = sorted(est)[int(0.05 * N)]
hi = sorted(est)[int(0.95 * N)]
r.kv("5th percentile of the estimate", lo, ".2f", "a")
r.kv("95th percentile", hi, ".2f", "a")
r.line()
f = PG["defect_fraction"]
r.line("Coupons: P(at least one shows a defect of fraction f = %.2f)" % f)
rows = [[k, 1 - (1 - f) ** k] for k in PG["coupons"]]
r.table(["coupons", "P(detect)"], rows, [".0f", ".4f"])
# [start: coupon]
def coupons_needed(f, conf):
    return math.ceil(math.log(1 - conf) / math.log(1 - f))
# [end: coupon]
r.kv("coupons for 0.90", coupons_needed(f, 0.90))
r.kv("coupons for 0.95", coupons_needed(f, 0.95))
r.kv("coupons for 0.99", coupons_needed(f, 0.99))
if MAIN:
    r.save(c.out("l_prog"))
c.publish(prog_true_life=(w0 - wmin) / rate, prog_t_hat=t_hat, prog_slope=b, prog_se_slope=se_b,
          prog_mean_est=mean_e, prog_mean_est_se=sd_e / math.sqrt(N), prog_sd_est=sd_e,
          prog_p5=lo, prog_p95=hi, prog_coupons95=coupons_needed(f, 0.95))
