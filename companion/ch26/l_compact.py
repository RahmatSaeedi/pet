"""The TeO2 target of 20 g in two shapes, by the reversed Monte Carlo of l_finite.py: the
long cylinder of Chapter 25/26 and a compact body of 3.5 cm3 (height = diameter), the volume
of the cube in Chapter 11's transport calculation. Only the shape (and with it the density
that the same mass needs) changes between the two lines.

    python companion/ch26/l_compact.py
"""
from __future__ import annotations

import math

import numpy as np

import l_finite as fin
from common import Report, model, save

VOL_CH11 = 3.5          # cm3, 20 g TeO2 (companion/ch11/expected/l_transport.txt)


def share(t: dict, r: float, height: float, scale: float, n: int, rng) -> float:
    tt = dict(t, sa=t["sa"] * scale, ss=t["ss"] * scale)
    sa, ss, th = fin.energies("Te", tt, n, rng)
    return float(model.mc_born_inside([(0.0, 0.0)], r, height, sa, ss, th, fin.D2, fin.SA2, rng).mean())


def main(n: int = 600000) -> dict:
    t = fin.cap.target("Te")
    rng = np.random.default_rng(5)
    h = fin.length_of("Te", t)
    v = math.pi * t["r"] ** 2 * h
    r2 = (VOL_CH11 / (2 * math.pi)) ** (1 / 3)
    a = share(t, t["r"], h, 1.0, n, rng)
    b = share(t, r2, 2 * r2, v / VOL_CH11, n, rng)
    rep = Report()
    rep.line("20 g of TeO2, bare, in endless water: mean flux inside over the empty place")
    rep.table(["shape", "R cm", "height cm", "volume cm3", "S", "fall %"],
              [["long cylinder", t["r"], h, v, a, 100 * (1 - a)], ["compact", r2, 2 * r2, VOL_CH11, b, 100 * (1 - b)]],
              ["", ".3f", ".3f", ".2f", ".4f", ".1f"])
    rep.line("Chapter 11, cube of 3.5 cm3 in the trap, transport of the core: 16 %")
    save(rep, "l_compact")
    return dict(long=a, compact=b)


if __name__ == "__main__":
    main()
