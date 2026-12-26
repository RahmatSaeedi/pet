"""Lesson b-saturation: saturation factor, time to a fraction of saturation,
cooling to delivery. Constant target, no burn-out (the Chapter 3 limit that
the next group generalises). Output: expected/l_b_sat.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data

PRODUCTS = ["Lu-177", "Cu-64", "I-131", "Mo-99"]


# [start: solve]
def saturation_rows(days):
    rows = []
    for nuc in PRODUCTS:
        lam = m.lam(nuc)
        row = [nuc, data.half_life(nuc, "d")]
        for d in days:
            row.append(1.0 - math.exp(-lam * d * c.DAY))
        rows.append(row)
    return rows


def time_to_fraction(nuc, frac):
    """Irradiation time (d) to reach `frac` of saturation: -ln(1-frac)/lam."""
    return -math.log(1.0 - frac) / m.lam(nuc) / c.DAY
# [end: solve]


def delivery_rows(t_irr_d, cool_h, ship_h):
    """Activity at delivery relative to the activity at saturation."""
    rows = []
    for nuc in PRODUCTS:
        lam = m.lam(nuc)
        s = 1.0 - math.exp(-lam * t_irr_d * c.DAY)
        keep = math.exp(-lam * (cool_h + ship_h) * c.HOUR)
        rows.append([nuc, s, keep, s * keep])
    return rows


def main():
    r = Report()
    days = [1, 2, 3, 5, 7, 14]
    r.line("Saturation factor S = 1 - exp(-lam t_irr), constant target")
    r.table(["product", "T1/2 d"] + [f"{d} d" for d in days],
            saturation_rows(days), ["s", ".4g"] + [".3f"] * len(days))
    r.line()
    rows = [[n, time_to_fraction(n, 0.5), time_to_fraction(n, 0.9),
             time_to_fraction(n, 0.99)] for n in PRODUCTS]
    r.table(["product", "50 % d", "90 % d", "99 % d"], rows,
            ["s", ".3f", ".3f", ".3f"])
    r.line("50 % = 1 half-life; 90 % = 3.32; 99 % = 6.64 half-lives")
    r.save("companion/ch25/expected/l_b_sat.txt")
    r = Report()
    dv = data.reg("ch25.delivery")
    r.line("Activity at delivery / activity at saturation (7 d irradiation,")
    r.line(f"{dv['cool_h']:.0f} h cooling + {dv['ship_h']:.0f} h shipping)")
    r.table(["product", "S(7 d)", "kept", "delivered"],
            delivery_rows(7.0, dv["cool_h"], dv["ship_h"]),
            ["s", ".4f", ".4f", ".4f"])
    r.save("companion/ch25/expected/l_b_sat2.txt")


if __name__ == "__main__":
    main()
