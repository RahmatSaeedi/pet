"""Lessons b-angular and b-current: numbers of the hand calculations.

Angular integrals over all directions (midpoint rule against the exact
values), the isotropic angular flux of the HRR flux trap (ANL benchmark
average thermal flux), its partial currents, the share of J+ carried near
the normal of a small hole, and a flux with a small forward excess
(phi/4 pi)(1 + eps mu). Writes lesson_b_angular.txt and
lesson_b_current.txt.
"""
from __future__ import annotations

import math

import numpy as np

from common import data
from homayoun.report import Report
import lib_b

EPS = data.reg("diffusion07.forward_peak_eps")   # (ج) shape only


def solve():
    phi = data.reg("hrr_anl.flux_leu_bol")[4]               # trap average
    ints = [
        ("int dOmega", lib_b.angular_integral(lambda m, x: 1 + 0 * m),
         4 * math.pi),
        ("int mu dOmega", lib_b.angular_integral(lambda m, x: m), 0.0),
        ("int mu^2 dOmega", lib_b.angular_integral(lambda m, x: m * m),
         4 * math.pi / 3),
        ("int Om_y^2 dOmega", lib_b.angular_integral(
            lambda m, x: (1 - m * m) * np.cos(x) ** 2), 4 * math.pi / 3),
    ]
    psi_iso = phi / (4 * math.pi)
    jp, jm = lib_b.partial_currents(lambda m, x: psi_iso + 0 * m)
    jpe, jme = lib_b.partial_currents(lib_b.linear_psi(phi, EPS))
    return dict(phi=phi, ints=ints, psi_iso=psi_iso,
                slab=2 * math.pi * psi_iso, jp=jp, jm=jm, jpe=jpe, jme=jme)


def main():
    s = solve()
    r = Report()
    r.line("Angular integrals (midpoint rule, 400 x 64)")
    r.table(["integral", "numerical", "exact"],
            [[k, v, e] for k, v, e in s["ints"]], ["s", ".6f", ".6f"])
    r.line()
    r.line("Share of isotropic directions within theta0 of one axis")
    r.table(["theta0 deg", "(1-cos)/2"],
            [[t, lib_b.cone_fraction(t)] for t in (1.0, 10.0, 30.0, 60.0)],
            [".0f", ".3e"])
    r.line()
    r.line("Isotropic angular flux in the flux trap (ANL, LEU, BOL)")
    r.kv("phi", s["phi"], ".4e", "1/(cm2 s)")
    r.kv("psi = phi/(4 pi)", s["psi_iso"], ".4e", "1/(cm2 s sr)")
    r.kv("slab psi(mu) = 2 pi psi = phi/2", s["slab"], ".4e", "1/(cm2 s)")
    r.save("companion/ch07/expected/lesson_b_angular.txt")

    r = Report()
    r.line("Isotropic flux of the trap, phi = %.4e 1/(cm2 s)" % s["phi"])
    r.kv("J+ (numerical)", s["jp"], ".4e", "1/(cm2 s)")
    r.kv("J+ = phi/4", s["phi"] / 4, ".4e", "1/(cm2 s)")
    r.kv("J = J+ - J-", s["jp"] - s["jm"], ".1e", "1/(cm2 s)")
    r.line()
    r.line("Share of J+ within theta0 of the normal: sin^2(theta0)")
    r.table(["theta0 deg", "directions", "J+ share"],
            [[t, lib_b.cone_fraction(t), lib_b.crossing_cone_fraction(t)]
             for t in (1.0, 10.0, 30.0, 60.0, 90.0)],
            [".0f", ".3e", ".3e"])
    r.kv("J+ within 1 deg, 1 cm2 hole", s["phi"] / 4
         * lib_b.crossing_cone_fraction(1.0), ".3e", "1/s")
    r.kv("the same with the J+ of the table below", s["jpe"]
         * lib_b.crossing_cone_fraction(1.0), ".3e", "1/s")
    r.line()
    r.line(f"Forward excess psi = (phi/4 pi)(1 + eps mu), eps = {EPS}")
    r.kv("J+ numerical", s["jpe"], ".5e", "1/(cm2 s)")
    r.kv("(phi/4)(1 + 2 eps/3)", s["phi"] / 4 * (1 + 2 * EPS / 3),
         ".5e", "1/(cm2 s)")
    r.kv("J- numerical", s["jme"], ".5e", "1/(cm2 s)")
    r.kv("J = J+ - J-", s["jpe"] - s["jme"], ".4e", "1/(cm2 s)")
    r.kv("eps phi/3", EPS * s["phi"] / 3, ".4e", "1/(cm2 s)")
    r.kv("J / phi", (s["jpe"] - s["jme"]) / s["phi"], ".4f")
    r.kv("J / J+", (s["jpe"] - s["jme"]) / s["jpe"], ".4f")
    r.save("companion/ch07/expected/lesson_b_current.txt")


if __name__ == "__main__":
    main()
