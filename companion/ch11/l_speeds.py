"""Chapter 11, generation time: mean speed of the thermal group in the fuel
cell, in water and in graphite, in the spectrum of the group constants (A-202).

For a 1/v absorber Sigma_a(v) = Sigma_a(v0) v0 / v, so the flux average of
Sigma_a and the flux average of 1/v belong together:
Sa2 = Sigma_a(v0) v0 <1/v>, hence v2 = 1/<1/v> = v0 Sigma_a(v0) / Sa2.
Sa2 is the EIR constant that the core model uses; Sigma_a(v0) comes from atom
densities and 2200 m/s cross sections. The fuel cell is not homogeneous: the
flux in the meat is lower than the mean flux of the cell, so Sigma_a(v0) is
first multiplied by Chapter 9's ratio (collision probability / flat flux).
"""
from __future__ import annotations

import os

from common import R, eir_fuel, load, reflector, xs
from homayoun.report import ROOT, Report

V0 = 2.2e5                    # cm/s
NA = 0.602214076              # 1e24 atoms per mol
DENSITY_C = "hrr.graphite_density"


def cell_2200() -> float:
    """Sigma_a at 2200 m/s of the fresh LEU cell of Chapter 9, flat flux."""
    c9 = load(9, "common")
    meat, on, w = c9.meat_anl("leu"), c9.other_n(), c9.cell_widths()
    vw, va = c9.extra_vf()
    al, water = xs("Al-27", "sigma_g"), c9.water_sa_2200()
    s5 = (xs("U-235", "g_f") * xs("U-235", "sigma_f")      # Westcott g: U-235 is
          + xs("U-235", "g_g") * xs("U-235", "sigma_g"))    # not exactly 1/v
    sa_meat = meat["N5"] * s5 + meat["N8"] * xs("U-238", "sigma_g") + meat["NAl"] * al
    sa_al = on["NAl_clad"] * al
    layers = [sa_meat, sa_al, water, vw * water + va * sa_al]
    return sum(s * t for s, t in zip(layers, w)) / sum(w)


def flux_shape_ratio() -> float:
    """Cell-averaged Sigma_a with the real flux shape over the flat-flux
    value (Chapter 9, we8_homog.txt, row Sigma_a)."""
    path = os.path.join(ROOT, "companion", "ch09", "expected", "we8_homog.txt")
    for line in open(path, encoding="utf-8"):
        if line.startswith("Sigma_a 1/cm"):
            flat, cp = map(float, line.split()[-2:])
            return cp / flat
    raise KeyError("Sigma_a 1/cm")


# [start: solve]
def solve():
    c9 = load(9, "common")
    n_c = R(DENSITY_C) / 12.011 * NA
    rows = [("fuel", cell_2200() * flux_shape_ratio(), eir_fuel(0.0).sa[1]),
            ("water", c9.water_sa_2200(), reflector("water").sa[1]),
            ("graphite", n_c * xs("C", "sigma_g"), reflector("graphite").sa[1])]
    return [(nm, s0, s2, V0 * s0 / s2) for nm, s0, s2 in rows]
# [end: solve]


def main():
    r = Report()
    r.kv("fuel cell, Sigma_a(2200), flat flux", cell_2200(), ".4f", "1/cm", 40)
    r.kv("real flux shape / flat flux (Ch 9)", flux_shape_ratio(), ".3f", "", 40)
    r.line()
    used = R("ch11.group_speed_cm_s")
    r.table(["region", "Sa(2200) 1/cm", "Sa2 (EIR) 1/cm", "speed cm/s", "used"],
            [[*row, used[row[0]]] for row in solve()],
            ["s", ".3e", ".3e", ".3e", ".1e"])
    r.kv("Maxwell spectrum, 293.6 K", V0 * 2 / 3.141592653589793 ** 0.5, ".3e", "cm/s", 40)
    r.save("companion/ch11/expected/l_speeds.txt")


if __name__ == "__main__":
    main()
