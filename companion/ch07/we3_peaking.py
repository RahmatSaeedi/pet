"""WE 7-3 (A): peak-to-average flux of a bare finite cylinder with the
HRR core's size: the benchmark's equal-area radius of the fuelled region
plus flux trap (22.72 cm) and the 600 mm active height, with and without
the benchmark's 8 cm extrapolation (reflector-savings) convention. The
buckling with 8 cm on all faces is checked against ANL's published value."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


def hrr_cylinder():
    """Equal-area radius (cm) and active height (cm) of the HRR core."""
    return data.reg("hrr.fuel_trap_radius_cm"), data.reg("hrr.active_height") / 10


# [start: solve]
def solve():
    r, h = hrr_cylinder()
    d8 = data.reg("hrr.axial_reflector_savings_cm")
    cases = [("d = 0 (closed form)", 0.0, 0.0),
             ("axial 8 cm only", 0.0, d8),
             ("8 cm on all faces", d8, d8),
             ("side 8 cm only", d8, 0.0)]
    rows = []
    for name, d_r, d_z in cases:
        rad, _ = model.fcyl_average_factors(r, h, d_r)
        _, ax = model.fcyl_average_factors(r, h, d_z)
        b2 = model.buckling("fcyl", r + d_r, h + 2 * d_z)
        rows.append((name, b2, 1 / rad, 1 / ax, 1 / (rad * ax)))
    return r, h, d8, rows
# [end: solve]


def main():
    r, h, d8, rows = solve()
    rep = Report()
    rep.kv("equal-area radius R (benchmark)", r, ".2f", "cm")
    rep.kv("active height H", h, ".0f", "cm")
    rep.kv("benchmark extrapolation length", d8, ".0f", "cm")
    rep.line()
    rep.table(["case", "B2 1/cm2", "radial", "axial", "total"],
              [list(x) for x in rows], ["s", ".4e", ".4f", ".4f", ".4f"])
    rep.kv("closed form J0/(2 J1) x pi/2", model.peak_to_average("fcyl"), ".4f")
    rep.kv("ANL buckling (TECDOC-233 F-1)",
           data.reg("hrr.anl_buckling_cm2"), ".4e", "1/cm2")
    rep.save("companion/ch07/expected/we3_peaking.txt")


if __name__ == "__main__":
    main()
