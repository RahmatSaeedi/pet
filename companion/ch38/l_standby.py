"""Lesson d-standby: the unavailability of a tested standby unit. Mean over a
test period, exact against lam T/2; Monte Carlo of the hidden-failure time;
the effect of testing on a sensor."""
import math
import common as c
import model as m
from homayoun.report import Report

r = Report()
lam = c.C["sensor_per_h"]
r.line(f"sensor dangerous undetected rate lam = {lam:g} /h (teaching, A-740)")
r.line()
rows = []
for T in (24.0, 168.0, 720.0, 2160.0, 8766.0, 43830.0):
    ex, ap = m.q_mean_periodic(lam, T), m.q_mean_approx(lam, T)
    rows.append([T, lam * T, ex, ap, ap / ex - 1.0, float(1 - math.exp(-lam * T))])
r.table(["T h", "lam T", "exact", "lam T/2", "approx err", "peak q(T)"], rows,
        [".0f", ".2e", ".4e", ".4e", ".2e", ".3e"])
r.line()
T = c.TST["test_interval_h"]
n = 400000
mean, se = m.sample_hidden_unavail(lam, T, n, c.rng(2))
r.line(f"hidden-failure sampling, T = {T:.0f} h, {n} samples")
r.kv("simulated mean unavailability", mean, ".4e")
r.kv("standard error of that mean", se, ".1e")
r.kv("exact formula (same model)", m.q_mean_periodic(lam, T), ".4e")
r.kv("difference in standard errors", (mean - m.q_mean_periodic(lam, T)) / se, ".2f")
c.publish(sb_mean=mean, sb_se=se, sb_exact=m.q_mean_periodic(lam, T))
r.save(c.out("l_standby"))
