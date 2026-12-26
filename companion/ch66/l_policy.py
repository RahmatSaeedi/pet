r"""Lesson c-policy: maintenance policy as a choice over the hazard curve (age replacement).
The Weibull scale and shape are READ from Chapter 38 (psa.bathtub); costs are relative (preventive = 1).
Raw strings only.  Run from the project root:  python -X utf8 companion/ch66/l_policy.py"""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
eta, k0 = c.BATH["weibull_eta_h"], c.BATH["weibull_k"]
cf0 = c.POL["cost_ratio"]
r = Report()
r.line("Age replacement on the Chapter 38 Weibull case (psa.bathtub, tag c)")
r.kv("scale eta", eta, ".0f", "h")
r.kv("shape k", k0, ".1f")
r.kv("mean life  eta Gamma(1+1/k)", m.mttf_weibull(eta, k0), ".1f", "h")
r.kv("cost ratio  failure / preventive", cf0, ".1f")
r.line()
# [start: cost]
def cost_rate(T, eta, k, cf):
    R = math.exp(-(T / eta) ** k)                 # survive to T: pay 1
    return (R + cf * (1 - R)) / m.mean_cycle_len(T, eta, k)
# [end: cost]
rows = []
for x in c.POL["block_t_grid_frac"]:
    T = x * eta
    rows.append([T, math.exp(-(T / eta) ** k0), cost_rate(T, eta, k0, cf0) * 1000.0])
r.table(["T h", "R(T)", "cost per 1000 h"], rows, [".0f", ".4f", ".4f"])
rtf = m.run_to_failure_rate(eta, k0, cf0)
r.kv("run to failure, per 1000 h", rtf * 1000, ".4f")
Topt, Copt = m.age_opt(eta, k0, cf0)
r.kv("best T", Topt, ".1f", "h")
r.kv("cost at best T per 1000 h", Copt * 1000, ".4f")
r.kv("saving against run to failure", 1 - Copt / rtf, ".4f", "(base: run to failure)")
r.kv("R(T*): chance a unit reaches T*", math.exp(-(Topt / eta) ** k0), ".4f")
r.kv("stationarity residual at T*", m.optimum_condition(Topt, eta, k0, cf0), ".2e")
r.line()
r.line("Shape sweep at cost ratio %.0f (T* in units of eta)" % cf0)
rows = []
for kk in c.POL["shape_grid"]:
    if kk <= 1.0:
        rows.append([kk, "-", 0.0, "never"])
        continue
    T, C = m.age_opt(eta, kk, cf0)
    rows.append([kk, T / eta, 1 - C / m.run_to_failure_rate(eta, kk, cf0), "yes"])
r.table(["k", "T*/eta", "saving", "replace?"], rows, [".1f", ".3f", ".4f", ""])
r.line()
r.line("Cost-ratio sweep at k = %.1f" % k0)
rows = []
for cf in c.POL["cost_ratio_grid"]:
    T, C = m.age_opt(eta, k0, cf)
    rows.append([cf, T, T / m.mttf_weibull(eta, k0), 1 - C / m.run_to_failure_rate(eta, k0, cf)])
r.table(["cf", "T* h", "T*/MTTF", "saving"], rows, [".1f", ".0f", ".3f", ".4f"])
if MAIN:
    r.save(c.out("l_policy"))
c.publish(policy_T_opt=Topt, policy_saving=1 - Copt / rtf, policy_cost_opt=Copt, policy_rtf=rtf,
          policy_stationarity=m.optimum_condition(Topt, eta, k0, cf0))
