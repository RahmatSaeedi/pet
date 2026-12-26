"""Lesson e-test: the average of a product is not the product of averages;
proof-test interval and its optimum for 1oo1 and 2oo3."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

lam, T = c.LAM_DU, c.T_PROOF
x = lam * T
r = Report()
r.kv("lambda_DU", lam, ".3e", "1/h")
r.kv("T_proof", T, ".0f", "h")
r.kv("x = lambda T", x, ".5f")
r.line()
r.line("mean missed-trip probability over one interval (hidden failures only)")
rows = []
vals = {}
for name, n, k, lead, naive in (
        ("1oo1", 1, 1, x / 2, x / 2),
        ("1oo2", 2, 1, x**2 / 3, (x / 2) ** 2),
        ("2oo3", 3, 2, x**2, 3 * (x / 2) ** 2),
        ("2oo4", 4, 2, x**3, 4 * (x / 2) ** 3)):
    ex = m.mean_missed_trip_periodic(lam, T, n, k)
    rows.append([name, ex, lead, naive, naive / ex])
    vals[name] = ex
r.table(["koon", "exact", "leading", "q_avg^j", "naive/exact"], rows,
        ["", ".4e", ".4e", ".4e", ".4f"], [6, 11, 11, 11, 11])
r.line("leading = integral of the leading term; q_avg^j = product of means")
r.line()
r.line("sampled check with EXAGGERATED lambda (x = 0.0876) so that pairs occur")
lam2 = 2.0e-5
rng = np.random.default_rng(5302)
NH = 6_000_000
rows = []
for name, n, k in (("1oo2", 2, 1), ("2oo3", 3, 2), ("2oo4", 4, 2)):
    ex = m.mean_missed_trip_periodic(lam2, T, n, k)
    mc, se = m.sample_missed_trip_periodic(lam2, T, n, k, NH, rng)
    rows.append([name, ex, mc, se, (mc - ex) / se])
    c.publish(**{f"mc_{name}_exact": ex, f"mc_{name}_sim": mc, f"mc_{name}_se": se})
r.table(["koon", "exact", "sampled", "se(sampled)", "(mc-ex)/se"], rows,
        ["", ".4e", ".4e", ".2e", "+.2f"], [6, 11, 11, 12, 11])
r.kv("histories per row", NH, "d")
r.line()
r.line("interval sweep: hidden part + test-downtime part")
t_test = c.T_TEST
r.line("1oo1: channel out for t_test every T: downtime term t_test / T")
r.line("2oo3, bypass REMOVES the tested channel (2oo2 left): term")
r.line("  (3 t_test / T) x P(miss | 2oo2) with P ~ lambda T (two channels, T/2 each)")
r.line("2oo3, bypass counts as TRIPPED (1oo2 left): term ~ (3 t_test/T)(lambda T/2)^2")
rows = []
for Tn in (730.0, 2190.0, 4380.0, 8760.0, 17520.0):
    h1 = lam * Tn / 2
    d1 = t_test / Tn
    h3 = m.mean_missed_trip_periodic(lam, Tn, 3, 2)
    d3 = (3 * t_test / Tn) * (lam * Tn)
    d3t = (3 * t_test / Tn) * (lam * Tn / 2) ** 2
    rows.append([Tn, h1 + d1, h3, d3, h3 + d3, d3t])
r.table(["T (h)", "1oo1 sum", "2oo3 hid", "dwn(rem)", "2oo3 sum", "dwn(trp)"],
        rows, [".0f", ".3e", ".3e", ".3e", ".3e", ".3e"],
        [7, 10, 10, 10, 10, 10])
r.line("sum = hidden + downtime; dwn(rem) is independent of T: 3 lambda t_test")
r.kv("3 lambda t_test", 3 * lam * t_test, ".3e")
r.line()
t1 = m.t_opt_single(lam, t_test)
r.kv("optimum T, 1oo1: sqrt(2 t/lam)", t1, ".1f", "h")
r.kv("1oo1 total at that T", lam * t1 / 2 + t_test / t1, ".4e")
r.kv("1oo1 total at T_proof", lam * T / 2 + t_test / T, ".4e")
r.kv("relative saving, base T_proof total", 1 - (lam * t1 / 2 + t_test / t1) / (lam * T / 2 + t_test / T), ".4f")
r.line()
h38 = c.ch38()["standby.test_interval_opt_h"]
r.line("Chapter 38 key standby.test_interval_opt_h (tag m), re-evaluated")
r.kv("key value", h38["value"], ".3f", "h")
r.kv("sqrt(2 x 0.5 / 5e-7)", math.sqrt(2 * 0.5 / 5e-7), ".3f", "h")
r.save(c.out("l_test"))
c.publish(topt1=t1, ch38_topt=h38["value"], mean_1oo2=vals["1oo2"], mean_2oo3=vals["2oo3"])
