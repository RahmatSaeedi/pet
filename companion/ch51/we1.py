"""WE 51-1: operating point of a retrofit fan on a duct and filter system (A-1019, tag c)."""
import math

import common as c
from homayoun.report import Report

W = c.R("we51")
dp0, q0, k, fdp = W["fan_dp0_Pa"], W["fan_q0_m3_s"], W["fan_k_Pa_per_m3s2"], W["fan_filter_dp_Pa"]
fl_load = W["fan_loaded_factor"]
a_ref = c.R("fan")["q_filter_ref_m3_s"]
r = Report()
# [start: solve]
a = fdp / a_ref                      # filter drop per unit flow, Pa/(m3/s)
A = dp0 / q0 ** 2 + k                # coefficient of q^2
def op(f):
    B = f * a
    q = (-B + math.sqrt(B * B + 4.0 * A * dp0)) / (2.0 * A)
    return q, dp0 * (1.0 - (q / q0) ** 2)
q_clean, dp_clean = op(1.0)
q_load, dp_load = op(fl_load)
# second route: bisection on the difference of the two curves
def gap(q, f):
    return dp0 * (1.0 - (q / q0) ** 2) - (k * q * q + f * a * q)
lo, hi = 0.0, q0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if gap(mid, 1.0) > 0 else (lo, mid)
q_bis = 0.5 * (lo + hi)
# [end: solve]
r.kv("A = dp0/q0^2 + k", A, ".4f", "Pa/(m3/s)^2")
r.kv("a = filter drop per unit flow", a, ".4f", "Pa/(m3/s)")
r.kv("flow, clean filters (quadratic)", q_clean, ".6f", "m3/s")
r.kv("pressure, clean filters", dp_clean, ".3f", "Pa")
r.kv("flow, clean filters (bisection)", q_bis, ".6f", "m3/s")
r.kv("difference of the two routes", q_bis - q_clean, ".2e", "m3/s")
r.kv("flow, loaded filters (f = 2.5)", q_load, ".6f", "m3/s")
r.kv("pressure, loaded filters", dp_load, ".3f", "Pa")
r.kv("flow fall, base: clean flow", 1.0 - q_load / q_clean, ".4f")
r.kv("filter part of the drop, loaded", fl_load * a * q_load, ".3f", "Pa")
r.kv("air power q dp, clean", q_clean * dp_clean, ".2f", "W")
r.kv("air power q dp, loaded", q_load * dp_load, ".2f", "W")
# speed rise that restores the clean flow: fan laws, dp0 s^2, q0 s
lo, hi = 1.0, 1.5
for _ in range(80):
    s = 0.5 * (lo + hi)
    B = fl_load * a
    A_s = dp0 * s * s / (q0 * s) ** 2 + k
    qs = (-B + math.sqrt(B * B + 4.0 * A_s * dp0 * s * s)) / (2.0 * A_s)
    lo, hi = (s, hi) if qs < q_clean else (lo, s)
r.kv("speed ratio that restores the clean flow", s, ".5f")
qs_, dps_ = qs, dp0 * s * s * (1.0 - (qs / (q0 * s)) ** 2)
r.kv("air power at that speed over clean power", qs_ * dps_ / (q_clean * dp_clean), ".4f")
r.save(c.out("we1"))
c.publish(we1_q=q_clean, we1_q_bis=q_bis, we1_q_load=q_load, we1_s=s)
