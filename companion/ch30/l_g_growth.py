"""Lesson sec-ch30-g-growth: growth of the impurity ratio and share over the
shelf-life of three campus products, with Chapter 4's regrowth formula.

    python companion/ch30/l_g_growth.py
"""
import math

import numpy as np

import common as c
from common import Report, csv, model, save
from homayoun.chapters import load


def pair(name, imp, prod, unit, b_feed, x0, times):
    lp = math.log(2) / c.data.half_life(prod, unit)
    li = math.log(2) / c.data.half_life(imp, unit)
    return name, lp, li, b_feed, x0, times


def main() -> None:
    rep = Report()
    m4 = load(4, "model")
    mo_b = float(c.data.nuc("Mo-99")["feed_Tc-99m_total_pct"]["low"]) / 100.0
    b_tc = 0.8764                                    # Chapter 4's working value
    cases = [
        pair("Mo-99/Tc-99m (h)", "Mo-99", "Tc-99m", "h", b_tc,
             c.t30("mo99_eluate")["x_e"], c.t30("shelf_times")["tc99m_h"]),
        pair("Ge-68/Ga-68 (h)", "Ge-68", "Ga-68", "h", 1.0,
             c.data.reg("gen_ge68.breakthrough_teaching"), c.t30("shelf_times")["ga68_h"]),
        pair("Lu-177m/Lu-177 (d)", "Lu-177m", "Lu-177", "d", 0.227,
             c.data.reg("chains04.lu177m_ratio_eob"), c.t30("shelf_times")["lu177_d"]),
    ]
    rows_csv = []
    for name, lp, li, b, x0, times in cases:
        k = b * lp / (lp - li)
        rep.line(f"{name}: x0 = {x0:.2e}, K = {k:.4f}, 1/K = {1 / k:.4f}")
        rows = []
        for t in times:
            free = float(model.ratio_after(x0, lp, li, t))
            full = float(model.mo_tc_ratio(x0, li, lp, b, t))
            ch4 = float(m4.breakthrough_with_regrowth(x0, k, (lp - li) * t))
            f = float(model.share_from_ratio(full))
            rows.append([t, free, full, ch4 - full, f])
            rows_csv.append([len(rows_csv), t, free, full])
        rep.table(["t", "rho free", "rho regrown", "minus Ch4", "share f_i"], rows,
                  [".1f", ".4e", ".4e", ".1e", ".4e"])
        rep.kv("time to x10 (free growth)", math.log(10) / (lp - li), ".2f")
        rep.kv("doubling time", math.log(2) / (lp - li), ".2f")
        dd = (lp - li) * times[-1]
        rep.kv("regrowth denominator 1 + K x0 (e^D - 1) at the last time",
               1.0 + k * x0 * (math.exp(dd) - 1.0), ".6f")
        rep.kv("x0 for a 1 % regrowth correction at the last time",
               0.01 / (k * (math.exp(dd) - 1.0)), ".3e")
        rep.line()
    save(rep, "l_g_growth")


if __name__ == "__main__":
    main()
