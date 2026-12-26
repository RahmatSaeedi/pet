"""Lesson j3: roof, the storey above, and the site boundary. The roof uses
the book's wall formula (l_vault); the site boundary applies Chapter 33's
skyshine table read from its expected/l_sky.txt (a text file, columns scraped, NOT a published key). Output: expected/l_roof.txt"""
from __future__ import annotations

import math
import os
import re

import numpy as np

import common as c
import l_vault as lv
from common import Report, m

CONV = 3600.0 * 1.602176634e-4      # (MeV cm2/g per cm2 per s) -> uGy/h


def ch33_sky():
    """(d_m, response per source photon) rows of the full Monte Carlo column."""
    path = os.path.join(c.HERE, "..", "ch33", "expected", "l_sky.txt")
    rows = []
    for ln in open(path, encoding="utf-8"):
        t = ln.split()
        if len(t) == 8 and t[0].isdigit():
            rows.append((float(t[0]), float(t[5]), float(t[6])))
    return rows


def sky_response(d_m, rows):
    x = np.log([r[0] for r in rows]); y = np.log([r[1] for r in rows])
    return float(np.exp(np.interp(math.log(d_m), x, y)))


def sky_se(d_m, rows):
    """Relative standard error of the full-MC tally, interpolated (Chapter 33)."""
    x = np.log([r[0] for r in rows]); y = [r[2] for r in rows]
    return float(np.interp(math.log(d_m), x, y))


def sky_fit(rows, dmin=99.0):
    """R = K exp(-d/lam)/d: straight line of ln(R d) against d, least squares.
    Returns K, lam (m), largest relative miss."""
    d = np.array([r[0] for r in rows if r[0] >= dmin])
    y = np.log(np.array([r[1] for r in rows if r[0] >= dmin]) * d)
    b, a = np.polyfit(d, y, 1)
    return math.exp(a), -1.0 / b, float(np.max(np.abs(np.exp(a + b * d - y) - 1)))


def main():
    cs, i_ua, q = lv.source()
    rs = c.r("roof_site")
    rep = Report()
    rep.line("Lesson j3: roof, storey above, site boundary")
    rep.line("Roof concrete (cm), lambda 14 cm, source and method of the walls")
    rep.line("case                       goal   T   dist m   t (cm)")
    cases = [("storey above, occupied", c.P_B, 1.0),
             ("storey above, occupied", c.P_A, 1.0),
             ("roof, maintenance only", c.P_B, 0.025),
             ("roof, maintenance only", c.P_A, 0.025)]
    for name, goal, t in cases:
        cs2 = dict(cs); cs2["r_in_m"] = rs["roof_distance_m"]
        tc = lv.wall_thickness(q, cs2, goal, t)
        rep.line(f"{name:25s} {goal:5.1f} {t:5.3f} {rs['roof_distance_m']:6.1f} {tc:8.1f}")
    rep.line("roof, P_B, occupancy sweep: T and thickness (cm)")
    for t in (1.0, 0.5, 0.2, 0.05, 0.025):
        cs3 = dict(cs); cs3["r_in_m"] = rs["roof_distance_m"]
        rep.line(f"  T={t:5.3f}  {lv.wall_thickness(q, cs3, c.P_B, t):7.1f}")
    cs2 = dict(cs); cs2["r_in_m"] = rs["roof_distance_m"]
    t_occ = lv.wall_thickness(q, cs2, c.P_B, 1.0)
    t_wall = lv.wall_thickness(q, cs, c.P_B, 1.0)
    rep.kv("roof (occupied above) minus wall, same goal (cm)", t_occ - t_wall, ".1f")
    rep.line()
    rows = ch33_sky()
    rep.line("Site boundary: photons escaping upward (Chapter 33 skyshine table)")
    rep.kv("escaping photon rate S (1/s), placeholder", rs["escape_photons_per_s"], ".1e")
    rep.kv("public hours per year", rs["public_hours_per_year"], ".0f")
    rep.line("Ch 33 tally: 200000 histories per distance; se = relative error")
    rep.line("d m   response/photon   uGy/h      mSv/a   share of P_B   se")
    s = rs["escape_photons_per_s"]
    for d in rs["site_d_m"]:
        r = sky_response(d, rows)
        rate = s * r * CONV
        ann = rate * rs["public_hours_per_year"] / 1000.0
        rep.line(f"{d:5.0f} {r:14.3e} {rate:10.3e} {ann:10.3e} {ann / c.P_B:9.2e} {sky_se(d, rows):6.3f}")
    r100 = sky_response(100.0, rows)
    s_goal = c.P_B * 1000.0 / (r100 * CONV * rs["public_hours_per_year"])
    rep.kv("S that alone reaches P_B at 100 m (1/s)", s_goal, ".2e")
    rep.kv("... as a multiple of the placeholder S", s_goal / s, ".1f")
    k, lam, miss = sky_fit(rows)
    rep.line("R = K exp(-d/lam) / d fitted to Chapter 33's table from 100 m on:")
    rep.kv("K, lam (m), largest miss", f"{k:.3e}, {lam:.0f}, {miss:.2f}")
    fit = lambda d: k * math.exp(-d / lam) / d
    for a, b in ((100.0, 200.0), (200.0, 300.0)):
        rep.line(f"  {a:.0f} -> {b:.0f} m: falls {sky_response(a, rows) / sky_response(b, rows):.2f} times; fit {fit(a) / fit(b):.2f};"
                 f" 1/d2 alone {(b / a) ** 2:.2f}")
    rep.line("(1 MeV photons, unbounded air, no ground or building: Chapter 33)")
    rep.save("companion/ch34/expected/l_roof.txt")


if __name__ == "__main__":
    main()
