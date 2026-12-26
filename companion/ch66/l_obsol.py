r"""Lesson h-obsol: obsolescence and the last-time buy (A-1308).  Chapter 62's no-replenishment Poisson count
(m62.pois_cdf) over the REMAINING life after the supplier stops.  Raw strings only."""
import math

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
OB = c.OB
S62 = data.reg("procure62.spares")
n, lam, tgt, Tend = OB["n_units"], OB["lam_per_year"], OB["target"], OB["support_end_year"]
assert n == S62["n_units"] and lam == S62["lam_per_year"]
r = Report()
r.line("Last-time buy: n units, lambda per a, support ends at year %.0f (A-1308)" % Tend)
r.kv("n", n)
r.kv("lambda (Chapter 62's)", lam, ".3f", "per a")
r.kv("target  P(N <= S)", tgt, ".2f")
r.line()
# [start: ltb]
def last_buy(mu, target):
    """smallest S with P(N <= S) >= target; no reorder after the last buy."""
    S = 0
    while c.m62.pois_cdf(S, mu) < target:
        S += 1
    return S
# [end: ltb]
rows = []
res = {}
for R in OB["remaining_years"]:
    mu = n * lam * R
    S = last_buy(mu, tgt)
    exc = sum((S - k) * c.m62.pois_pmf(k, mu) for k in range(S + 1))
    rows.append([R, mu, S, S - mu, S / mu, exc, exc / S])
    res[R] = (mu, S, exc)
r.table(["years left", "mu", "S", "S - mu", "S/mu", "E[left over]", "share unused"], rows,
        [".0f", ".2f", ".0f", ".2f", ".3f", ".3f", ".3f"])
r.line()
r.line("The same fleet when the failure rate climbs (wear-out): rate x (1 + g t/R)")
rows = []
for R in (10.0, 20.0):
    for g in (0.0, 0.5, 1.0):
        mu = n * lam * R * (1 + g / 2)           # integral of lambda (1 + g t/R) dt over [0, R]
        rows.append([R, g, mu, last_buy(mu, tgt)])
r.table(["years left", "growth g", "mu", "S"], rows, [".0f", ".1f", ".2f", ".0f"])
r.line()
r.line("Confidence level against S, 10 years left")
for R in (10.0,):
    mu = n * lam * R
    for conf in (0.5, 0.9, 0.95, 0.99):
        r.kv("S for P(N <= S) >= %.2f, %.0f years left" % (conf, R), last_buy(mu, conf))
if MAIN:
    r.save(c.out("l_obsol"))
c.publish(ob_S10=res[10.0][1], ob_mu10=res[10.0][0], ob_S30=res[30.0][1], ob_mu30=res[30.0][0],
          ob_S5=res[5.0][1], ob_exc10=res[10.0][2])
