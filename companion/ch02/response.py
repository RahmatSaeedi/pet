"""Chapter 2 lesson (sec-ch02-g-components): response of two facing
detectors of width d to a point source moved across the mid-plane.

Closed form (eq-ch02-triangle): overlap d - 2|u|, a triangle of FWHM d/2.
Check: Monte Carlo of isotropic lines through the point (small angles,
uniform in tan phi), counting lines whose two ends both land on a detector.
Detector width: the HS-1 crystal (A-024); separation: Vision ring (tag b).
"""
from __future__ import annotations

import numpy as np

import model
from inputs import data
from homayoun.report import Report, write_csv


def fwhm_of(u, y):
    """FWHM of a sampled single-peaked curve by linear interpolation."""
    y = np.asarray(y) / np.max(y)
    above = np.where(y >= 0.5)[0]
    i, j = above[0], above[-1]
    left = np.interp(0.5, [y[i - 1], y[i]], [u[i - 1], u[i]])
    right = np.interp(0.5, [y[j + 1], y[j]], [u[j + 1], u[j]])
    return right - left


# [start: solve]
def solve(n=400000, seed=5):
    d = data.reg("hs1.crystal_mm")[0]                       # mm
    sep = 10.0 * data.reg("pet_scanners.vision_ring_cm")    # mm
    rng = np.random.default_rng(seed)
    u = np.linspace(-d, d, 81)
    tmax = 2.0 * d / sep                  # wide enough to cover the crystal
    tan = rng.uniform(-tmax, tmax, n)
    mc = []
    for uu in u:
        x1 = uu + sep / 2 * tan
        x2 = uu - sep / 2 * tan
        mc.append(np.mean((np.abs(x1) <= d / 2) & (np.abs(x2) <= d / 2)))
    mc = np.array(mc)
    exact = model.pair_response(u, d)
    return d, sep, u, mc / mc.max(), exact
# [end: solve]


def main():
    d, sep, u, mc, exact = solve()
    r = Report()
    r.kv("detector width d", d, ".1f", "mm")
    r.kv("detector separation", sep, ".0f", "mm")
    r.kv("FWHM, closed form d/2", d / 2, ".3f", "mm")
    r.kv("FWHM, Monte Carlo", fwhm_of(u, mc), ".3f", "mm")
    r.kv("largest |MC - exact|", float(np.max(np.abs(mc - exact))), ".3f")
    r.save("companion/ch02/expected/response.txt")
    write_csv("diagrams/data/ch02-pair-response.csv", ["u", "mc", "exact"],
              [[a, b, c] for a, b, c in zip(u, mc, exact)])


if __name__ == "__main__":
    main()
