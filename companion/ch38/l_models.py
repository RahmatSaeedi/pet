"""Lesson c-models: the bathtub hazard (three Weibull terms), Weibull shape
and quantiles, MTTF of Weibull for several k."""
import numpy as np
import common as c
import model as m
from homayoun.report import Report, write_csv

B = c.BATH
t = np.array([10.0, 100.0, 1000.0, 5000.0, 20000.0, 50000.0, 80000.0])

r = Report()
r.line("Bathtub hazard h(t) = infant + flat + wear-out (teaching parameters)")
r.line()
rows = []
for ti in t:
    inf = B["infant_w"] * float(m.weibull_h(ti, B["infant_eta_h"], B["infant_k"]))
    wear = float(m.weibull_h(ti, B["wear_eta_h"], B["wear_k"]))
    rows.append([ti, inf, B["flat_per_h"], wear, inf + B["flat_per_h"] + wear])
r.table(["t h", "infant", "flat", "wear-out", "total /h"], rows,
        [".0f", ".2e", ".2e", ".2e", ".2e"])
r.line()
r.line("Weibull with the same eta: shape sets the hazard trend")
rows = []
for k in (0.5, 1.0, 2.0, 2.5, 4.0):
    eta = B["weibull_eta_h"]
    rows.append([k, m.weibull_mean(eta, k), m.weibull_quantile(0.5, eta, k),
                 m.weibull_quantile(0.1, eta, k), float(m.weibull_h(2 * eta, eta, k) / m.weibull_h(eta, eta, k))])
r.table(["k", "MTTF h", "median h", "t10 h", "h(2eta)/h(eta)"], rows,
        [".1f", ".0f", ".0f", ".0f", ".3f"])
r.line()
eta, k = B["weibull_eta_h"], B["weibull_k"]
y = [float(np.log(-np.log(m.weibull_r(x, eta, k)))) for x in (5000.0, 10000.0)]
r.kv("R(5000 h), R(10000 h)", f"{float(m.weibull_r(5000.0, eta, k)):.3f}, {float(m.weibull_r(10000.0, eta, k)):.3f}")
r.kv("ln(-ln R) at the two times", f"{y[0]:.3f}, {y[1]:.3f}")
r.kv("slope against ln t", (y[1] - y[0]) / float(np.log(2.0)), ".3f")
r.save(c.out("l_models"))
tt = np.logspace(0, 5, 200)
write_csv("diagrams/data/ch38-bathtub.csv", ["t", "h"],
          [[x, float(m.bathtub_h(x, B))] for x in tt])
