"""Lesson sec-ch30-f-fit: the half-life from THREE counts, by hand.

Three 10-minute counts of a Ga-68 sample (synthetic record, drawn once from
Poisson with a fixed seed) at mid-times 0, 30 and 60 min. Weighted straight
line through (t, ln N) with weights w = N, step by step as the lesson does it.

    python companion/ch30/l_f_three.py
"""
import math

import numpy as np

import common as c
from common import Report

SAVE = "companion/ch30/expected/l_f_three.txt"
_R = c.t30("three_counts")              # register ch30.three_counts (A-598), teaching
T_MID = np.array(_R["mid_min"], dtype=float)   # min
N0 = float(_R["n0_counts"])             # expected counts in the first interval
SEED = int(_R["seed"])


def record() -> np.ndarray:
    lam = c.lam_s("Ga-68") * 60.0
    rng = np.random.default_rng(SEED)
    return rng.poisson(N0 * np.exp(-lam * T_MID)).astype(float)


def main() -> None:
    rep = Report()
    n = record()
    y = np.log(n)
    w = n
    sw = w.sum()
    tb = (w * T_MID).sum() / sw
    yb = (w * y).sum() / sw
    sxx = (w * (T_MID - tb) ** 2).sum()
    sxy = (w * (T_MID - tb) * (y - yb)).sum()
    b = sxy / sxx
    ub = 1.0 / math.sqrt(sxx)
    th = math.log(2) / -b
    uth = th * ub / abs(b)
    lam_ref = c.lam_s("Ga-68") * 60.0
    rep.line(f"Three synthetic 10-min counts of Ga-68 (seed {SEED})")
    rep.table(["t mid / min", "N", "ln N", "w = N"],
              [[t, x, yy, x] for t, x, yy in zip(T_MID, n, y)], [".0f", ".0f", ".5f", ".0f"])
    rep.kv("sum w", sw, ".0f")
    rep.kv("weighted mean t", tb, ".4f", "min")
    rep.kv("weighted mean ln N", yb, ".5f")
    rep.kv("S_tt = sum w (t - tbar)^2", sxx, ".4e", "min^2")
    rep.kv("S_ty = sum w (t - tbar)(y - ybar)", sxy, ".3f", "min")
    rep.kv("slope b = S_ty / S_tt", b, ".6f", "1/min")
    rep.kv("u(b) = 1/sqrt(S_tt)", ub, ".6f", "1/min")
    rep.kv("T1/2 = ln2 / -b", th, ".2f", "min")
    rep.kv("u(T1/2) = T u(b)/|b|", uth, ".2f", "min")
    rep.kv("relative u", uth / th * 100, ".2f", "%")
    rep.kv("evaluated T1/2 (ENSDF)", math.log(2) / lam_ref, ".2f", "min")
    rep.kv("z = (fit - ref) / u", (th - math.log(2) / lam_ref) / uth, ".2f")
    res = (y - (yb + b * (T_MID - tb))) * np.sqrt(w)
    rep.kv("chi2 (1 degree of freedom)", float((res ** 2).sum()), ".3f")
    rep.save(SAVE)


if __name__ == "__main__":
    main()
