"""Lesson h-buckling: critical sizes and volumes of bare shapes made of one
material (Lamarsh Example 6.8 U-235/graphite mixture, 2e-4 g U-235 per
cm3; one-group, extrapolated sizes), and the least-volume cylinder."""
from __future__ import annotations

import math

from common import data, lamarsh_example, lamarsh_u_graphite, model
import lib_h
from homayoun.report import Report


# [start: solve]
def solve():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    bm2 = model.material_buckling(c["kinf"], c["L2"])
    sizes = lib_h.critical_sizes(bm2)
    vols = lib_h.volumes(bm2)
    return c, bm2, sizes, vols
# [end: solve]


def main():
    c, bm2, s, v = solve()
    r = Report()
    r.kv("k_inf (U-235/graphite, Ex. 6.8)", c["kinf"], ".4f")
    r.kv("L^2", c["L2"], ".0f", "cm2")
    r.kv("B_m^2 = (k_inf - 1)/L^2", bm2, ".4e", "1/cm2")
    r.kv("B_m = sqrt(B_m^2)", bm2 ** 0.5, ".4e", "1/cm")
    r.line()
    r.line("Critical extrapolated sizes (B_g^2 = B_m^2)")
    r.kv("slab thickness pi/B", s["slab"], ".1f", "cm")
    r.kv("sphere radius pi/B", s["sphere"], ".1f", "cm")
    r.kv("infinite cylinder radius j/B", s["cylinder"], ".1f", "cm")
    r.kv("cube side sqrt3 pi/B", s["cube"], ".1f", "cm")
    r.kv("least-volume cylinder R", s["fcyl_R"], ".1f", "cm")
    r.kv("least-volume cylinder H", s["fcyl_H"], ".1f", "cm")
    r.kv("H/R", s["fcyl_H"] / s["fcyl_R"], ".4f")
    r.line()
    r.table(["shape", "V m3", "V B^3", "V/V sphere"],
            [[k, v[k] / 1e6, lib_h.volume_constants()[k],
              v[k] / v["sphere"]] for k in ("sphere", "fcyl", "cube")],
            ["s", ".1f", ".2f", ".4f"])
    r.kv("cube surface / sphere surface, same V",
         lib_h.surface_ratio_cube_sphere(), ".4f", width=42)
    r.line()
    rt = data.reg("hrr.fuel_trap_radius_cm") + 8.0
    ht = data.reg("hrr.active_height") / 10 + 16.0
    b2 = model.buckling("fcyl", rt, ht)
    r.line("HRR-size cylinder with 8 cm savings on every side")
    r.kv("H/R, extrapolated sizes", ht / rt, ".2f")
    r.kv("V over the least volume, same B^2",
         math.pi * rt ** 2 * ht / lib_h.volumes(b2)["fcyl"], ".3f")
    r.save("companion/ch07/expected/lesson_h_buckling.txt")


if __name__ == "__main__":
    main()
