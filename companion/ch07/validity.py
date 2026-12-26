"""Lesson c-validity: sizes of HRR benchmark features measured in
transport mean free paths of water, aluminium and graphite (diffusion
needs regions several lambda_tr thick)."""
from __future__ import annotations

from common import data, derived_from_table_ii3, graphite_hrr, moderator
from homayoun.report import Report
import lib_d

FEATURES = [("plate", "hrr.plate_thickness"), ("clad", "hrr.clad_thickness"),
            ("channel", "hrr.water_channel"), ("side plate", "hrr.side_plate"),
            ("active height", "hrr.active_height")]


# [start: solve]
def solve():
    lam = {"H2O": 3 * moderator("H2O")["D_cm"],
           "Al": 3 * derived_from_table_ii3("Al", lib_d.awr("Al"))[0],
           "C 1.7": 3 * graphite_hrr()[0]}
    rows = []
    for label, key in FEATURES:
        size = data.reg(key) / 10.0                 # mm -> cm
        rows.append((label, size, *[size / v for v in lam.values()]))
    pitch = [float(x) for x in data.reg("hrr.pitch").split("x")]
    rows.append(("pitch (77 mm)", pitch[0] / 10,
                 *[pitch[0] / 10 / v for v in lam.values()]))
    r_trap = data.reg("hrr.fuel_trap_radius_cm")
    rows.append(("core radius", r_trap, *[r_trap / v for v in lam.values()]))
    return lam, rows
# [end: solve]


def main():
    lam, rows = solve()
    r = Report()
    for k, v in lam.items():
        r.kv(f"lambda_tr = 3D, {k}", v, ".2f", "cm")
    r.line()
    r.line("Feature size in transport mean free paths")
    r.table(["feature", "size cm", "in H2O", "in Al", "in C 1.7"],
            [list(x) for x in rows], ["s", ".3f", ".2f", ".3f", ".3f"])
    r.line()
    r.line("The same in the core mixture (cell constants, two groups)")
    d1, d2 = data.reg("hrr_xs2g.fuel_leu_bu0")[:2]
    r.kv("lambda_tr = 3D, fast and thermal", f"{3 * d1:.2f}, {3 * d2:.2f} cm")
    r.table(["feature", "fast", "thermal"],
            [[n, x / (3 * d1), x / (3 * d2)] for n, x, *_ in rows[-3:]],
            ["s", ".1f", ".1f"])
    r.save("companion/ch07/expected/validity.txt")


if __name__ == "__main__":
    main()
