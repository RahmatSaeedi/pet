"""Lesson i-life: carbonation depth sqrt(t), time to reach the bar, a lognormal
population of covers and coefficients, exact against Monte Carlo, scale effect."""
import math

import common as c
import model as m
from homayoun.report import Report

D = c.R("durability")
cm, cov, km, kg = D["cover_median_mm"], D["cover_cov"], D["k_median"], D["k_gsd"]
N, seed = D["mc_n"], D["seed"]
r = Report()
r.line("deterministic: x = K sqrt(t), t_init = (c/K)^2")
for cc in (30, 40, 50):
    for K in (2.0, 3.0, 4.0):
        r.line(f"  c = {cc} mm, K = {K:.1f} mm/sqrt(a): t_init = {m.carb_time_years(cc, K):7.1f} a")
r.line()
sc = math.sqrt(math.log(1 + cov ** 2))
sk = math.log(kg)
mu = 2 * math.log(cm) - 2 * math.log(km)
sig = 2 * math.sqrt(sc ** 2 + sk ** 2)
r.kv("sigma of ln c", sc, ".4f")
r.kv("sigma of ln K", sk, ".4f")
r.kv("median of t_init", math.exp(mu), ".2f", "a")
r.kv("sigma of ln t_init", sig, ".4f")
r.kv("mean of t_init (lognormal)", math.exp(mu + sig * sig / 2), ".1f", "a")
r.line()
r.line("P(initiated by t): exact normal-of-log against Monte Carlo")
r.line(f"  years   exact     MC       se(MC)   (MC-exact)/se   N={N}")
for t in D["years"]:
    ex, _, _ = m.init_prob_exact(t, cm, cov, km, kg)
    p, se = m.init_prob_mc(t, cm, cov, km, kg, N, seed)
    r.line(f"  {t:5d}  {ex:.5f}  {p:.5f}  {se:.5f}   {(p - ex) / se:8.2f}")
    if t == 50:
        c.publish(life_p50_exact=ex, life_p50_mc=p, life_p50_se=se, life_mc_n=N)
r.line()
Ns = D["spots"]
r.line(f"weakest-link scale effect: {Ns} independent spots")
for t in (25, 50, 75):
    ex, _, _ = m.init_prob_exact(t, cm, cov, km, kg)
    r.line(f"  {t:3d} a: per spot {ex:.5f} -> any spot {m.weakest_link(ex, Ns):.5f}")
r.line("time at which a single spot has 1 % and 50 % probability:")
for pq in (0.01, 0.05, 0.50):
    z = m.ND.inv_cdf(pq)
    r.line(f"  p={pq:4.2f}: t = {math.exp(mu + sig * z):8.2f} a")
r.line("time at which 1000 spots give a 50 % chance that one has initiated:")
p1 = 1 - 0.5 ** (1 / Ns)
r.kv("  per-spot probability needed", p1, ".6f")
r.kv("  time", math.exp(mu + sig * m.ND.inv_cdf(p1)), ".2f", "a")
r.line()
r.line("sensitivity of the median t_init (median K 3.0, cover 40):")
for lbl, cc, K in (("cover -10 %", 36, 3.0), ("cover +10 %", 44, 3.0), ("K -10 %", 40, 2.7), ("K +10 %", 40, 3.3)):
    t = m.carb_time_years(cc, K)
    r.line(f"  {lbl:<12}: {t:7.2f} a  ({t / m.carb_time_years(40, 3.0) - 1:+.3f})")
c.publish(life_median=math.exp(mu), life_sigma=sig)
r.save(c.out("l_life"))
