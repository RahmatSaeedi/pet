"""Lesson d-geom: the distance distribution f(r) of a line source and of a disk source.

Closed forms, checked against sampled epicentres, and the quadrature trap: in the
variable r the line-source density has an inverse-square-root singularity at the
foot of the perpendicular, so Gauss nodes in r converge slowly while nodes in the
position x along the fault converge at once.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

L = c.FAULT


def cdf_line(rho, src=L):
    d0, x1, x2 = src["d0"], src["x1"], src["x2"]
    if rho <= d0:
        return 0.0
    a = math.sqrt(rho * rho - d0 * d0)
    return (min(x2, a) - max(x1, -a)) / (x2 - x1) if min(x2, a) > max(x1, -a) else 0.0


def pdf_line(r, src=L):
    """f(r) = sum over the two branches x = +-sqrt(r^2 - d0^2) inside [x1, x2] of r / (L sqrt(r^2-d0^2))."""
    d0, x1, x2 = src["d0"], src["x1"], src["x2"]
    if r <= d0:
        return 0.0
    a = math.sqrt(r * r - d0 * d0)
    k = (1 if x1 <= a <= x2 else 0) + (1 if x1 <= -a <= x2 else 0)
    return k * r / ((x2 - x1) * a)


def main():
    rp = Report()
    d0, x1, x2 = L["d0"], L["x1"], L["x2"]
    rmin, rmax = d0, math.hypot(d0, max(abs(x1), abs(x2)))
    rp.line(f"line source: d0 = {d0} km, x in [{x1}, {x2}] km, length {x2 - x1} km")
    rp.line(f"r ranges from {rmin:.2f} to {rmax:.2f} km")
    rng = np.random.default_rng(4207)
    n = 1_000_000
    x = x1 + (x2 - x1) * rng.random(n)
    rs = np.sqrt(d0 * d0 + x * x)
    rp.line(f"sampled epicentres: n = {n}")
    rows = []
    worst = 0.0
    for rho in (16.0, 20.0, 30.0, 40.0, 55.0, 60.0):
        ex = cdf_line(rho)
        mc = float((rs <= rho).mean())
        se = math.sqrt(max(mc * (1 - mc), 1e-12) / n)
        worst = max(worst, abs(mc - ex) / se)
        rows.append([rho, ex, mc, se, (mc - ex) / se])
    rp.table(["rho [km]", "exact P(r<=rho)", "sampled", "se", "diff/se"], rows,
             [".1f", ".6f", ".6f", ".6f", "+.2f"])
    rp.line(f"largest |diff|/se = {worst:.2f} over {len(rows)} radii")
    rp.line()
    rp.line("disk source: P(r <= rho) = (rho/R)^2 for the centred disk of radius R")
    R = c.AREA["radius"]
    th = R * np.sqrt(rng.random(n))
    rows = []
    for rho in (10.0, 30.0, 45.0, 55.0):
        ex = (rho / R) ** 2
        mc = float((th <= rho).mean())
        se = math.sqrt(mc * (1 - mc) / n)
        rows.append([rho, ex, mc, se, (mc - ex) / se])
    rp.table(["rho [km]", "exact", "sampled", "se", "diff/se"], rows, [".1f", ".6f", ".6f", ".6f", "+.2f"])
    rp.line()
    rp.line("the integral of g(r) = exp(-r/30) f(r) dr over the line source")
    # exact reference: dense Gauss-Legendre in x
    xg, wg = m.gl(400, x1, x2)
    ref = float(np.sum(wg * np.exp(-np.sqrt(d0 * d0 + xg * xg) / 30.0)) / (x2 - x1))
    rp.line(f"reference (400 Gauss nodes in x) = {ref:.10f}")
    rows = []
    prev_x = prev_r = None
    errs = {}
    for nn in (4, 8, 16, 32, 64, 128):
        xg, wg = m.gl(nn, x1, x2)
        ix = float(np.sum(wg * np.exp(-np.sqrt(d0 * d0 + xg * xg) / 30.0)) / (x2 - x1))
        # r-variable: the two branches integrate separately over r in [d0, r_end]
        tot = 0.0
        for lo_x, hi_x in ((max(0.0, x1), x2), (max(0.0, -x2), -x1)):
            if hi_x <= lo_x:
                continue
            r_lo, r_hi = math.hypot(d0, lo_x), math.hypot(d0, hi_x)
            rg, wr = m.gl(nn, r_lo, r_hi)
            f = rg / ((x2 - x1) * np.sqrt(rg * rg - d0 * d0))
            tot += float(np.sum(wr * np.exp(-rg / 30.0) * f))
        errs[nn] = (abs(ix - ref) / ref, abs(tot - ref) / ref)
        rows.append([nn, ix, abs(ix - ref) / ref, tot, abs(tot - ref) / ref])
    rp.table(["nodes", "in x", "rel err x", "in r", "rel err r"], rows,
             ["d", ".8f", ".2e", ".8f", ".2e"])
    c.publish(geom_sample_worst_z=worst, geom_err_x_16=errs[16][0], geom_err_r_16=errs[16][1],
              geom_err_r_128=errs[128][1], geom_err_x_8=errs[8][0])
    rp.save(c.out("l_geom"))


if __name__ == "__main__":
    main()
