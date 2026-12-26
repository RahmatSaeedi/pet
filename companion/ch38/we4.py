"""WE 38-4 (E): gamma-Poisson update of a failure rate, by hand and program."""
import math
import common as c
import model as m
from homayoun.report import Report

B = c.BAYES
a0, b0 = B["prior_alpha"], B["prior_alpha"] / B["prior_mean_per_h"]
n, t = B["failures"], B["hours"]
r = Report()
r.kv("prior a, b (h)", f"{a0} , {b0:.0f}")
r.kv("prior mean", a0 / b0, ".3e", "/h")
r.kv("data: failures , hours", f"{n} , {t:.0f}")
# [start: update]
a1, b1 = m.gamma_update(a0, b0, n, t)
# [end: update]
r.kv("posterior a, b (h)", f"{a1} , {b1:.0f}")
r.kv("posterior mean", a1 / b1, ".4e", "/h")
r.kv("posterior mode (a-1)/b", (a1 - 1) / b1, ".4e", "/h")
r.kv("posterior standard deviation sqrt(a)/b", math.sqrt(a1) / b1, ".4e", "/h")
r.kv("posterior 5 % / 95 %", f"{m.gamma_ppf(0.05, a1, b1):.3e} / {m.gamma_ppf(0.95, a1, b1):.3e}")
r.kv("MLE n/t", n / t, ".4e", "/h")
r.kv("weight of the prior (b0/(b0+t))", b0 / (b0 + t), ".4f")
r.kv("check: prior mean x w + MLE x (1-w)", (b0 / (b0 + t)) * a0 / b0 + (t / (b0 + t)) * n / t, ".4e")
r.line()
r.line("mission of 720 h with the posterior")
T = 720.0
r.kv("failure probability, plug-in mean rate", 1 - math.exp(-a1 / b1 * T), ".5e")
r.kv("failure probability, predictive", 1 - m.predictive_reliability(a1, b1, T), ".5e")
r.line()
a2, b2 = m.gamma_update(a1, b1, B["failures2"], B["hours2"])
r.kv("second record, posterior mean", a2 / b2, ".4e", "/h")
r.kv("second record, 5 % / 95 %", f"{m.gamma_ppf(0.05, a2, b2):.3e} / {m.gamma_ppf(0.95, a2, b2):.3e}")
r.save(c.out("we4"))
