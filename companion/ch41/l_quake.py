"""Lesson d-seismic: a design level read from Chapter 42's hazard curve, and the failure
frequency of a component whose median capacity is that level or a multiple of it.
Hazard: Chapter 42's own model and sources. Output: expected/l_quake.txt"""
import importlib.util
import math
import os
import sys
import numpy as np
import common as c
from common import Report, ROOT

BINS = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5]
BETA = 0.4


def curve():
    """(model of Chapter 42, function a -> lambda). Loaded apart: both chapters have a model.py."""
    old = {k: sys.modules.pop(k, None) for k in ("common", "model")}
    p42 = os.path.join(ROOT, "companion", "ch42")
    sys.path.insert(0, p42)
    try:
        spec = importlib.util.spec_from_file_location("common42", os.path.join(p42, "common.py"))
        c42 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(c42)
        m42 = sys.modules["model"]
    finally:
        sys.path.remove(p42)
        for k in ("common", "model"):
            sys.modules.pop(k, None)
            if old[k] is not None:
                sys.modules[k] = old[k]
    gm = c42.GM["pga"]
    return m42, lambda a: float(m42.hazard(c42.SOURCES, a, gm, 32, 32))


def main():
    m42, haz = curve()
    ad = c.hv(42, "seismic.pga_10000_a")
    zs = np.logspace(math.log10(0.02), math.log10(6.0), 400)
    lam = np.array([haz(z) for z in zs])

    def pf(am, b=BETA):
        return float(m42.pf_numeric(zs, lam, am, b))

    r = Report()
    r.kv("design level, 1e-4 per year", ad, ".4f", "g")
    r.kv("hazard there", haz(ad), ".3e", "1/a")
    r.line("by hand: capacity median = design level, beta 0.4")
    tot = 0.0
    for a, b in zip(BINS[:-1], BINS[1:]):
        mid, d = math.sqrt(a * b), haz(a) - haz(b)
        f = m42.ndtr(math.log(mid / ad) / BETA)
        tot += d * f
        r.line(f"{a:5.2f} {b:5.2f} {mid:6.3f} z {math.log(mid / ad) / BETA:+6.2f} {d:9.2e} {f:8.4f} {d * f:9.2e}")
    r.kv("sum", tot, ".2e")
    r.kv("integral", pf(ad), ".3e")
    r.line("k  A_m  lambda(A_m)  P_F  beta 0.2, 0.4, 0.6")
    for k in (1.0, 1.5, 2.0, 2.5, 3.0):
        r.line(f"{k:4.1f} {k * ad:6.3f} {haz(k * ad):9.2e} {pf(k * ad, .2):9.2e} {pf(k * ad):9.2e} {pf(k * ad, .6):9.2e}")
    for target in (1e-4, 1e-5):
        lo, hi = 0.5, 6.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if pf(mid * ad) > target else (lo, mid)
        r.kv(f"capacity/design for {target:.0e}", lo, ".3f")
    r.save("companion/ch41/expected/l_quake.txt")


if __name__ == "__main__":
    main()
