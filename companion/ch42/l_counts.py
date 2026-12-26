"""Lessons c-frame, e-fit: the thirty yearly maxima, counted level by level, and the three decades."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report


def moments(v):
    """Mean, sd and the Gumbel location and scale by moments."""
    s = float(np.std(v, ddof=1))
    b = s * math.sqrt(6.0) / math.pi
    return float(np.mean(v)), s, float(np.mean(v)) - m.EULER * b, b


def main():
    r = Report()
    x = np.round(c.flood_record(), 2)
    yr = c.FIRST_YEAR + np.arange(len(x))
    r.line("thirty yearly maxima [m] (invented river), by decade")
    for i in range(3):
        r.line(f"  {yr[10 * i]}-{yr[10 * i + 9]}: " + " ".join(f"{v:.2f}" for v in x[10 * i:10 * i + 10]))
    r.line(f"largest: {x.max():.2f} m in {yr[x.argmax()]}")
    r.line()
    rows = []
    for z in (4.0, 4.5, 5.0, 5.5, 6.0, 6.5):
        k = int((x > z).sum())
        rows.append([z, k, k / 30.0, 100.0 / math.sqrt(k) if k else float("nan")])
    r.line("fraction p of years above a level and the frequency L with p = 1 - exp(-L):")
    r.line("  " + "; ".join(f"{q[0]:.1f} m: p {q[2]:.3f}, L {-math.log(1 - q[2]):.3f}" for q in rows if q[1]))
    r.table(["level [m]", "years above", "per year", "1/sqrt N [%]"], rows, [".1f", "d", ".3f", ".0f"])
    r.line()
    rows, pub = [], []
    for nm, v in [("first decade", x[:10]), ("second", x[10:20]), ("third", x[20:30]), ("all thirty", x),
                  ("without 1998", np.delete(x, x.argmax()))]:
        me, s, loc, sc = moments(v)
        rows.append([nm, me, s, sc, loc, loc + sc * m.y_of_T(100.0), loc + sc * m.y_of_T(1e4)])
        pub.append([float(t) for t in rows[-1][1:]])
    r.table(["sample", "mean", "sd", "scale", "loc", "x(100 a)", "x(1e4 a)"], rows, ["s"] + [".3f"] * 4 + [".2f"] * 2)
    c.publish(cnt_dec=pub)
    write_csv(c.csv("record"), ["year", "x"], [[int(a), float(b)] for a, b in zip(yr, x)])
    xs = np.sort(x)[::-1]
    write_csv(c.csv("emp"), ["x", "rate"], [[float(v), (i + 1) / 30.0] for i, v in enumerate(xs)])
    r.save(c.out("l_counts"))


if __name__ == "__main__":
    main()
