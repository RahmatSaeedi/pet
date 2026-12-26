"""Lesson c-reliab: R, F, f and the hazard h for a constant-hazard unit and a
wearing unit; MTTF as the area under R; conditional survival."""
import numpy as np
import common as c
import model as m
from homayoun.report import Report, write_csv

lam = 2.0e-5                      # 1/h, teaching value for the lesson
eta, k = c.BATH["weibull_eta_h"], c.BATH["weibull_k"]
t = np.array([0.0, 1000, 5000, 10000, 20000, 50000])


# [start: table]
def table():
    rows = []
    for ti in t:
        r_e, r_w = float(m.r_exp(ti, lam)), float(m.weibull_r(ti, eta, k))
        h_w = float(m.weibull_h(ti, eta, k)) if ti > 0 else 0.0
        rows.append([ti, r_e, 1 - r_e, lam, r_w, 1 - r_w, h_w])
    return rows
# [end: table]


r = Report()
r.line(f"constant hazard lam = {lam:g} /h;  Weibull eta = {eta:g} h, k = {k}")
r.line()
r.table(["t h", "R_exp", "F_exp", "h_exp", "R_wbl", "F_wbl", "h_wbl"],
        table(), [".0f", ".4f", ".4f", ".1e", ".4f", ".4f", ".2e"])
r.line()
mt_e = m.mean_from_r(lambda x: m.r_exp(x, lam), 40 / lam)
mt_w = m.mean_from_r(lambda x: m.weibull_r(x, eta, k), 12 * eta)
r.kv("MTTF exp, area under R", mt_e, ".1f", "h")
r.kv("MTTF exp, 1/lam", 1 / lam, ".1f", "h")
r.kv("MTTF Weibull, area under R", mt_w, ".1f", "h")
r.kv("MTTF Weibull, eta Gamma(1+1/k)", m.weibull_mean(eta, k), ".1f", "h")
r.line()
r.line("P(fail in next 1000 h | alive at t0)")
rows = [[t0, m.conditional_failure(t0, 1000.0, lambda x: m.r_exp(x, lam)),
         m.conditional_failure(t0, 1000.0, lambda x: m.weibull_r(x, eta, k))]
        for t0 in (0.0, 5000.0, 10000.0, 20000.0)]
r.table(["t0 h", "exponential", "Weibull"], rows, [".0f", ".5f", ".5f"])
r.line()
r.kv("1000 pumps, two percent less each 1000 h, after 50 steps", 1000 * 0.98 ** 50, ".0f")
r.kv("1000 exp(-1)", 1000 * float(np.exp(-1.0)), ".0f")
r.save(c.out("l_reliab"))
tt = np.linspace(0, 30000, 121)
write_csv("diagrams/data/ch38-reliab.csv", ["t", "Rexp", "Rw", "hw"],
          [[x, float(m.r_exp(x, lam)), float(m.weibull_r(x, eta, k)),
            float(m.weibull_h(x, eta, k)) if x > 0 else 0.0] for x in tt])
