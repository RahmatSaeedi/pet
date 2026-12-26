r"""The walls of lesson d-wall with the photons scattered in the lead added (reads expected/wall_mc.json).

For every line: transmission = B(E, x) exp(-mu_nocoh x).  B is interpolated linearly in x (B = 1 at 0; the
last value is kept beyond the last grid point) and linearly in E between the computed lines; lines above the
highest computed one take its B, lines below the lowest computed one that of the lowest.  Raw strings only."""
import json
import math
import os

import numpy as np

import common as c
import model as m
from homayoun.report import ROOT, Report

J = json.load(open(os.path.join(ROOT, "companion", "ch57", "expected", "wall_mc.json"), encoding="utf-8"))
EN = sorted(float(k) for k in J["B"])
G = np.array([0.0] + J["grid_mm"])
mu0 = c.mu_nocoh("lead")
mu1 = c.mu_total("lead")


def B1(E, x_mm):
    b = [1.0] + J["B"][f"{E}"]
    return float(np.interp(x_mm, G[:len(b)], b))


def B(E, x_mm):
    return float(np.interp(E, EN, [B1(e, x_mm) for e in EN]))


def T_scatter(kept, x_mm):
    return sum(w * B(E, x_mm) * math.exp(-mu0(E) * x_mm / 10) for E, w in kept)


def wall_mm(kept, T):
    lo, hi = 0.0, 60.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if T_scatter(kept, mid) > T else (lo, mid)
    return (lo + hi) / 2


def walls():
    out = {}
    for n in ("I-131", "F-18", "Lu-177"):
        kept, _ = c.weights(n)
        T = m.required_T(c.P_T, c.BATCH_GBQ[n] * 1000, c.GK(n), c.D_OP)
        x0 = 10 * m.thickness_for(T, kept, mu1)
        x1 = 10 * m.thickness_for(T, kept, mu0)
        x2 = wall_mm(kept, T)
        out[n] = dict(T=T, narrow=x0, nocoh=x1, scatter=x2, behind=T_scatter(kept, x0) / T)
    return out


def main():
    r = Report()
    r.line("Lead walls with the photons scattered in the wall (Monte Carlo B per line)")
    w = walls()
    r.table(["batch", "narrow", "no-coh", "scatter", "extra mm", "extra %", "behind"],
            [[n, v["narrow"], v["nocoh"], v["scatter"], v["scatter"] - v["narrow"], 100 * (v["scatter"] / v["narrow"] - 1), v["behind"]] for n, v in w.items()],
            ["s", ".2f", ".2f", ".2f", ".2f", ".1f", ".2f"])
    r.line("behind = kerma behind the narrow-beam wall over the target")
    kept, _ = c.weights("I-131")
    r.kv("35 mm wall, all I-131 lines with scatter", 100 * T_scatter(kept, c.PUZ["wall_mm"]), ".3f", "%")
    r.kv("B of 637 keV at 30 mm", B(0.637, 30.0), ".3f")
    r.kv("B of 364 keV at 30 mm", B(0.364489, 30.0), ".3f")
    r.save(c.out("wall_scatter"))
    return w


if __name__ == "__main__":
    main()
