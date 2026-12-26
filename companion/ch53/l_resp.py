"""Lesson c-resp: the response-time chain, worst case against root-sum-square,
and the dynamic allowance r x D. Reads Chapter 37's delay keys by name."""
import math

import common as c
import model as m
from homayoun.report import Report

R = c.RESP
parts = {"sensor": R["sensor_tau_s"], "trip unit": R["trip_unit_s"],
         "logic cycle": R["logic_cycle_s"], "actuator": R["actuator_s"]}
r = Report()
r.line("response chain (register A-1044, tag c): each part, seconds")
for k, v in parts.items():
    r.kv(k, v, ".3f", "s")
tot = sum(parts.values())
rss = math.sqrt(sum(v * v for v in parts.values()))
r.kv("sum (worst-case stacking)", tot, ".3f", "s")
r.kv("root-sum-square", rss, ".3f", "s")
r.kv("RSS / sum", rss / tot, ".4f")
tol = 0.10
rss_tol = math.sqrt(sum((tol * v) ** 2 for v in parts.values()))
r.line("tolerance of each part +-10 percent (assumed): combine by RSS")
r.kv("RSS of the tolerances", rss_tol, ".4f", "s")
r.kv("nominal sum + RSS of tolerances", tot + rss_tol, ".4f", "s")
r.kv("nominal sum + linear sum of tolerances", tot * (1 + tol), ".4f", "s")
r.line()
ramp = c.SP["ramp_au_per_s"]
r.kv("ramp rate (A-1043)", ramp, ".2f", "a.u./s")
r.kv("dynamic allowance r x D, sum", ramp * tot, ".4f", "a.u.")
r.kv("dynamic allowance r x D, RSS", ramp * rss, ".4f", "a.u.")
r.line()
r.line("a sampled logic adds between 0 and one cycle to the delay")
Tc = parts["logic cycle"]
r.kv("worst-case sampling delay", Tc, ".3f", "s")
r.kv("mean sampling delay Tc/2", Tc / 2, ".3f", "s")
r.line()
r.line("Chapter 37 (tag m, read by name): peak power against shutdown delay")
h = c.ch37()
k0 = "ria.fast_1p50.peak_MW_delay_0125e-4s"
k1 = "ria.fast_1p50.peak_MW"
k2 = "ria.fast_1p50.peak_MW_delay_1000e-4s"
p0, p1, p2 = h[k0]["value"], h[k1]["value"], h[k2]["value"]
r.kv("delay 12.5 ms, peak", p0, ".2f", "MW")
r.kv("delay 25 ms, peak", p1, ".2f", "MW")
r.kv("delay 100 ms, peak", p2, ".2f", "MW")
r.kv("peak ratio for a doubled delay", p1 / p0, ".4f")
r.kv("peak ratio for a quadrupled delay", p2 / p1, ".4f")
r.kv("log-log slope 12.5 -> 25 ms", math.log(p1 / p0) / math.log(2.0), ".4f")
r.kv("log-log slope 25 -> 100 ms", math.log(p2 / p1) / math.log(4.0), ".4f")
r.save(c.out("l_resp"))
c.publish(resp_tol_rss=rss_tol, resp_sum=tot, resp_rss=rss, ch37_ratio_double=p1 / p0, ch37_ratio_quad=p2 / p1)
