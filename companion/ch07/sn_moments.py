"""Lesson c-legendre: Legendre moments of the S_N angular flux in the
LA-13511 Ua-1-0-SL critical slab. phi_1 is the current; phi_2 measures
how far the angular flux is from the P1 (linear in mu) shape; the ratio
J / (-D dphi/dx) tests Fick's law with D = 1/(3 Sigma_t)."""
from __future__ import annotations

import numpy as np

from common import la13511, sn
from homayoun.report import Report

POINTS = [0.1, 0.3, 0.5, 0.7, 0.9, 0.98]
WEAK = [0.1, 0.5, 0.7, 0.9, 0.93, 0.95, 0.96, 0.97, 0.98]


# [start: solve]
def solve(cells=400, angles=16):
    b = la13511("Ua")
    mat = {"st": b["sigma_t"], "ss": b["sigma_s"],
           "nusf": b["nu"] * b["sigma_f"]}
    sl = sn.Slab([(b["rc_slab"], cells, mat)], angles)
    k, phi = sl.k_eigen("reflect")
    q = (sl.ss + sl.nusf / k) * phi              # total isotropic emission
    m0, m1, m2 = sl.moments(q, "reflect")
    d = 1.0 / (3.0 * b["sigma_t"])
    grad = np.gradient(m0, sl.x)
    rows = []
    for u in POINTS:
        i = int(u * cells)
        rows.append((u, m0[i] / m0[0], m1[i] / m0[i], m2[i] / m0[i],
                     m1[i] / (-d * grad[i])))
    return k, rows


def weak_absorber(c=0.99, half=20.0, cells=400, angles=16):
    """Same test in a nearly pure scatterer with a uniform source."""
    sl = sn.Slab([(half, cells, {"st": 1.0, "ss": c, "s": 1.0})], angles)
    phi = sl.fixed_source("reflect")
    m0, m1, m2 = sl.moments(sl.ss * phi + sl.s, "reflect")
    grad = np.gradient(m0, sl.x)
    return [(u, half * (1 - u), m1[int(u * cells)] / m0[int(u * cells)],
             m2[int(u * cells)] / m0[int(u * cells)],
             m1[int(u * cells)] / (-grad[int(u * cells)] / 3.0))
            for u in WEAK]
# [end: solve]


def main():
    k, rows = solve()
    r = Report()
    r.kv("k of the benchmark slab (S16)", k, ".6f")
    r.line()
    r.table(["x/rc", "phi0", "phi1/phi0", "phi2/phi0", "J/(-D dphi/dx)"],
            [list(x) for x in rows], [".2f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Nearly pure scatterer (c = 0.99, 20 mfp half-slab, uniform source)")
    r.table(["x/half", "mfp to face", "phi1/phi0", "phi2/phi0",
             "J/(-D dphi/dx)"],
            [list(x) for x in weak_absorber()],
            [".2f", ".1f", ".4f", ".4f", ".4f"])
    r.save("companion/ch07/expected/sn_moments.txt")


if __name__ == "__main__":
    main()
