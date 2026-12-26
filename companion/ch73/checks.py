r"""Chapter 73 checks: two routes to one number.  No row compares with a measurement, and the text says so."""
import json
import math
import os

import numpy as np

import common as c
import l_number as ln
import l_supply as ls
import model as m
from homayoun.report import ROOT

rows = []


def add(key, value, diff, se=None, n=None):
    rows.append([key, float(value), float(diff), se, n])


if __name__ == "__main__":
    rng = np.random.default_rng(1973)
    s = ls.spells()
    for k, p, q in (("daily3", s["p3d_hand"], s["p3d"]), ("renew3", s["p3r_hand"], s["p3r"])):
        add(k, p, p - q, math.sqrt(p * (1 - p) / s["Y"]), s["Y"])
    p = m.p_diff_at_least(100, .07, 2)
    N = 200000
    a, b = rng.binomial(100, .07, N), rng.binomial(100, .07, N)
    add("chance2", p, p - (np.abs(a - b) >= 2).mean(), math.sqrt(p * (1 - p) / N), N)
    n = math.ceil(m.n_per_period(.08, .06))
    add("power", .80, .80 - ln.power_sim(rng, .08, .06, n, N), math.sqrt(.16 / N), N)
    ex, _ = ln.step_sd_exact()
    mc = ln.its_mc()
    add("step", ex, ex - mc["sd"], ex / math.sqrt(2 * mc["runs"]), mc["runs"])
    p = m.share_suppressed(3.0, 5)
    x = rng.poisson(3.0, N)
    add("cells", p, p - ((x > 0) & (x < 5)).mean(), math.sqrt(p * (1 - p) / N), N)
    p = m.any_false_alarm(20)
    add("alarms", p, p - (rng.random((N, 20)) < .05).any(1).mean(), math.sqrt(p * (1 - p) / N), N)
    for k, v, d, se, n in rows:
        assert abs(d) < (3.5 * se if se else 1e-9), (k, d, se)
        print(f"{k:<10} {v:.5f}  difference {d:+.6f}" + (f"  = {d / se:+.1f} se" if se else ""))
    with open(os.path.join(ROOT, "companion", "ch73", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"rows": rows}, fh, indent=1)
