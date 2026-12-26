"""Lesson i-bayes: gamma-Poisson updating of a failure rate and beta-binomial
updating of a probability on demand; predictive reliability; a grid check."""
import math
import common as c
import model as m
from homayoun.report import Report

B = c.BAYES
a0 = B["prior_alpha"]
b0 = a0 / B["prior_mean_per_h"]


# [start: update]
def update(alpha, beta, n, t):
    """Gamma(alpha, beta) prior, n failures in t hours -> posterior."""
    a, b = alpha + n, beta + t
    return a, b, a / b, m.gamma_ppf(0.05, a, b), m.gamma_ppf(0.95, a, b)
# [end: update]


r = Report()
r.line(f"prior Gamma(a={a0}, b={b0:.0f} h): mean {a0 / b0:.2e} /h")
r.kv("prior 5 % / 95 % quantiles", f"{m.gamma_ppf(0.05, a0, b0):.2e} / {m.gamma_ppf(0.95, a0, b0):.2e}")
r.kv("prior error factor sqrt(q95/q05)", math.sqrt(m.gamma_ppf(0.95, a0, b0) / m.gamma_ppf(0.05, a0, b0)), ".2f")
r.line()
rows = []
for lab, n, t in (("1 failure, 40 000 h", B["failures"], B["hours"]),
                  ("0 failures, 50 000 h", B["failures2"], B["hours2"]),
                  ("both records", B["failures"] + B["failures2"], B["hours"] + B["hours2"]),
                  ("10 failures, 400 000 h", 10, 400000.0)):
    a, b, mean, lo, hi = update(a0, b0, n, t)
    rows.append([lab, n / t, mean, lo, hi])
r.table(["records", "MLE n/t", "post. mean", "5 %", "95 %"], rows,
        ["s", ".2e", ".2e", ".2e", ".2e"])
r.line()
a1, b1, *_ = update(a0, b0, B["failures"], B["hours"])
a2, b2, mean2, *_ = update(a1, b1, B["failures2"], B["hours2"])
a3, b3, mean3, *_ = update(a0, b0, B["failures"] + B["failures2"], B["hours"] + B["hours2"])
r.kv("sequential update, posterior mean", mean2, ".6e")
r.kv("all records at once", mean3, ".6e")
r.line()
n, t = B["failures"], B["hours"]
grid = m.grid_posterior_mean(a0, b0, n, t, 2.0e-3)
r.kv("posterior mean by grid integration", grid, ".6e")
r.kv("posterior mean by conjugate algebra", (a0 + n) / (b0 + t), ".6e")
c.publish(bayes_grid=grid, bayes_conj=(a0 + n) / (b0 + t))
r.line()
a, b, mean, *_ = update(a0, b0, n, t)
for T in (24.0, 720.0, 8766.0):
    r.kv(f"R({T:.0f} h): plug mean / predictive", f"{math.exp(-mean * T):.6f} / {m.predictive_reliability(a, b, T):.6f}")
r.line()
d, k = B["demands"], B["demand_failures"]
pa, pb = 0.5, 0.5   # Jeffreys prior Beta(1/2, 1/2)
r.line(f"probability on demand: {k} failure in {d} demands, Beta(0.5,0.5) prior")
r.kv("posterior mean", (pa + k) / (pa + pb + d), ".5f")
r.kv("posterior 5 % / 95 %", f"{m.beta_ppf(0.05, pa + k, pb + d - k):.5f} / {m.beta_ppf(0.95, pa + k, pb + d - k):.5f}")
r.kv("MLE k/d", k / d, ".5f")
r.line()
# [start: three]
ps = (1e-4, 1e-3, 3e-3)                     # the only three values allowed
like = [(1 - x) ** 2485 for x in ps]        # empty record of 2485 demands
prod = [y / 3 for y in like]                # equal priors
post = [y / sum(prod) for y in prod]
# [end: three]
r.line("three values of p, equal priors, 0 failures in 2485 demands")
r.table(["p", "P(record)", "product", "posterior"], [list(v) for v in zip(ps, like, prod, post)],
        [".0e", ".4f", ".4f", ".4f"])
r.kv("posterior mean", sum(x * y for x, y in zip(ps, post)), ".2e")
c.publish(three_mean=sum(x * y for x, y in zip(ps, post)))
r.line()
bb = b0 + 90000.0
r.kv("one year (8766 h), a = 2.5, b = 140000: predictive", m.predictive_reliability(a0 + 1, bb, 8766.0), ".4f")
r.kv("  mean rate put into exp(-lam t)", math.exp(-(a0 + 1) / bb * 8766.0), ".4f")
r.save(c.out("l_bayes"))
