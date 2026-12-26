"""Plot data of the Chapter 41 figures (diagrams/data/ch41-*.csv)."""
from __future__ import annotations

import math

import numpy as np

import common as c
import l_d_class
import l_quake
import wall as w
from common import m
from homayoun.report import write_csv


def csv(name):
    return f"diagrams/data/ch41-{name}.csv"


def main():
    p = c.reg("phases")
    parts, _ = m.phase_rework(p["closed_share"], p["knowledge"], p["fan_out"])
    write_csv(csv("phases"), ["i", "closed", "rework"], [[i, 100 * a, 100 * x] for i, (a, x) in enumerate(zip(p["closed_share"], parts))])
    write_csv(csv("hours"), ["h", "t"], [[h, w.with_(hours=h)] for h in np.logspace(1, 3.7, 60)])
    x = w.inputs()
    t0 = w.with_()
    rows = []
    for i, k in enumerate(("h0", "hours", "goal", "r0", "lam")):
        rows.append([i, w.with_(**{k: x[k] * (0.9 if k in ("goal", "r0") else 1.1)}) - t0])
    write_csv(csv("ten"), ["i", "dt"], rows)
    # the classes: index now and with the dose of the first draft for heat removal (s5 only is named in the text)
    F, D, Fcf, rws = l_d_class.main()
    write_csv(csv("class"), ["i", "E"], [[i, r[6]] for i, r in enumerate(sorted((r for r in rws if r[6] > 0), key=lambda r: -r[6]))])
    m42, haz = l_quake.curve()
    ad = c.hv(42, "seismic.pga_10000_a")
    zs = np.logspace(math.log10(0.02), math.log10(6.0), 400)
    lam = np.array([haz(z) for z in zs])
    write_csv(csv("quake"), ["k", "b2", "b4", "b6"], [[k] + [float(m42.pf_numeric(zs, lam, k * ad, b)) for b in (.2, .4, .6)]
                                                      for k in np.linspace(1, 3, 41)])
    write_csv(csv("margin"), ["rho", "M"], [[r, m.stack_corr(6, 0.1, r)] for r in np.linspace(0, 1, 51)])
    write_csv(csv("uneven"), ["cv", "N"], [[v, 100 / (1 + v * v)] for v in np.linspace(0, 1, 41)])
    write_csv(csv("nothing"), ["e", "P"], [[e, math.exp(-15 * e)] for e in np.linspace(0, 0.7, 41)])


if __name__ == "__main__":
    main()
