"""Lesson c-target: burn-up of the target and ingrowth of the target from its
lighter neighbour (Lu-175 -> Lu-176). Output: expected/l_c_target.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def burnup_fraction(rate_per_s: float, t_s: float) -> float:
    """Fraction of target atoms consumed after t: 1 - exp(-R t)."""
    return 1.0 - math.exp(-rate_per_s * t_s)


def lu176_after(theta: float, t_s: float, ingrowth: bool) -> float:
    """Lu-176 atoms at t per initial Lu atom (element), enriched to theta."""
    sc = c.lu_direct()
    net = c.lu_network(sc, with_ingrowth=ingrowth)
    n = net.advance([1.0 - theta, theta, 0.0, 0.0], t_s, True)
    return n[1]
# [end: solve]


def main():
    r = Report()
    t = 7.0 * c.DAY
    rows = []
    for nuc, pos in (("Lu-176", "trap"), ("Lu-176", "core"), ("Yb-176", "trap"),
                     ("Cu-63", "trap"), ("Te-130", "trap"), ("Mo-98", "trap")):
        rate = c.r_ng(nuc, pos)
        rows.append([nuc, pos, rate, rate * c.DAY,
                     100 * burnup_fraction(rate, t),
                     math.log(2) / rate / c.DAY])
    r.line("Target burn-up in 7 d (removal = capture rate, no product loss)")
    r.table(["target", "position", "R 1/s", "R per d", "burnt % 7 d",
             "half-life d"], rows, ["s", "s", ".3e", ".3e", ".3g", ".4g"])
    r.line("half-life of the target atoms = ln2 / R")
    r.line()
    sc = c.lu_direct()
    r.kv("Lu-175 capture rate (trap)", sc["r175"], ".3e", "1/s")
    r.kv("Lu-175 burnt in 7 d", 100 * burnup_fraction(sc["r175"], t), ".3f", "%")
    fm = m.act("lu175_isomer_population")
    r.kv("share of Lu-175 captures to the Lu-176 isomer (ENSDF)", fm, ".3f")
    r.kv("rate Lu-175 -> ground-state Lu-176", sc["r175"] * (1 - fm), ".3e", "1/s")
    r.line()
    nat = data.abundance("Lu-176")
    cases = [("natural", nat), ("enriched", float(sc["theta176"]))]
    out = []
    for name, th in cases:
        with_in = lu176_after(th, t, True)
        no_in = lu176_after(th, t, False)
        out.append([name, th, th * math.exp(-sc["r176"] * t) / th,
                    with_in / th, 100 * (with_in / no_in - 1.0)])
    r.line("Lu-176 per initial Lu-176 atom at 7 d")
    r.table(["target", "theta176", "no ingrowth", "with ingrowth",
             "ingrowth gain %"], out, ["s", ".5f", ".4f", ".4f", ".2f"])
    r.line("gain = (with / without) - 1 : Lu-175 capture refills the target")
    r.save("companion/ch25/expected/l_c_target.txt")


if __name__ == "__main__":
    main()
