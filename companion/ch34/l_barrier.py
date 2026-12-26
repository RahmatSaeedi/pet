"""Lesson e-curve: transmission of lead and concrete for a wide 511 keV beam:
narrow beam, this chapter's Monte Carlo curve, two published Archer curves.
Writes diagrams/data/ch34-transmission.csv and expected/l_barrier.txt"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

import common as c
from common import Report, m, write_csv

GRID = {"Pb": [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0,
               6.0, 7.0, 8.0],
        "concrete": [0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0]}


def build_curve(refresh=False):
    """The curve is kept in the CSV; --refresh repeats the Monte Carlo (minutes)."""
    if os.path.exists(c.CSV_CURVE) and not refresh:
        return [list(map(float, r)) for r in np.genfromtxt(c.CSV_CURVE, delimiter=",", skip_header=1)]
    mc = c.r("mc_settings")
    rows = []
    for tag, mat in ((1.0, "Pb"), (2.0, "concrete")):
        for x in GRID[mat]:
            if x == 0.0:
                rows.append([tag, x, 1.0, 0.0, 1.0])
                continue
            n = mc["histories"] * (10 if mat == "Pb" and x >= 5.0 else 1)      # deep lead: rare photons
            r = m.mc_broad_beam(mat, x, n=n, seed=mc["seed"])
            rows.append([tag, x, r["B"], r["se"], r["unscattered"]])
    write_csv("diagrams/data/ch34-transmission.csv", ["mat", "x_cm", "B", "se", "narrow"], rows, ".6g")
    return rows


def main():
    rows = build_curve("--refresh" in sys.argv)
    rep = Report()
    rep.line(f"wide 511 keV beam; n = {c.r('mc_settings')['histories']} per thickness, x10 from 5 cm of lead")
    for tag, mat in ((1.0, "Pb"), (2.0, "concrete")):
        rep.line()
        rep.line(f"{mat}: mu = {m.mu_lin(mat):.4f} /cm, TVL narrow = {m.tvl(mat):.3f} cm")
        rep.line("x(cm)   narrow     MC        se/B %   TG-108    GATE fit  MC/narrow")
        for t, x, b, se, nar in rows:
            if t == tag and x > 0:
                rep.line(f"{x:5.2f}  {nar:9.3e} {b:9.3e} {se / b * 100:7.2f}  {c.archer_b(x, mat):9.3e} "
                         f"{m.archer_b(x, *c.gate(mat)):9.3e} {b / nar:8.2f}")
        rep.line("layers from B = 1 (cm): B, narrow, MC, TG-108, GATE fit")
        for bt in (0.5, 0.25, 0.1, 0.01, 0.001):
            rep.line(f"  {bt:5.3f} {m.narrow_x(bt, mat):8.3f} {c.mc_x(bt, mat):8.3f} {c.archer_x(bt, mat):8.3f} "
                     f"{m.archer_x(bt, *c.gate(mat)):8.3f}")
        lo = c.mc_x(0.05, mat)
        rep.kv("later half-value layer, B 0.05 -> 0.025 (cm)", c.mc_x(0.025, mat) - lo, ".3f")
        rep.kv("later tenth-value layer, B 0.05 -> 0.005 (cm)", c.mc_x(0.005, mat) - lo, ".3f")
        rep.kv("TG-108 slope far away: ln2/alpha (cm)", math.log(2) / c.archer(mat)[0], ".3f")
    rep.save("companion/ch34/expected/l_barrier.txt")


if __name__ == "__main__":
    main()
