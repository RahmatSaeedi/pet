"""Lesson i-stack: how much slack does the uptake-room calculation stack, and
what pushes the other way? Output: expected/l_stack.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_source as src
import l_suite as ls

SHEET_MM = c.r("realistic")["rounded_up_lead_mm"]      # one lead sheet, teaching value


def stack():
    """Factors expected / assumed for the uptake room, d = 2.5 m, T = 1."""
    re = c.r("realistic")
    return [("81 % of the planned patients come", re["utilization"]),
            ("neighbour present half the time", re["occupancy_factor_office"]),
            ("average distance 3.2 m, not 2.5 m", (c.GEO["d_wall_m"] / re["d_average_m"]) ** 2)]


def base():
    d1 = ls.annual_unshielded_mSv(ls.visits(2))
    b = m.b_required(c.P_B, c.GEO["d_wall_m"], 1.0, 1.0, d1)
    x = c.mc_x(b, "Pb") * 10
    xs = math.ceil(x / SHEET_MM - 1e-9) * SHEET_MM
    return d1, b, x, xs


def all_rows():
    """(name, factor) of the slack, then of what pushes the other way."""
    d1, b, x, xs = base()
    down = stack() + [("whole sheets", c.b_of(xs / 10) / b)]
    up = [("body is not a point: 2.5 m value", src.body_by_distance()["250"]["all"] / c.FB),
          ("third scanner", c.UP["scanners_expanded"] / c.UP["scanners_now"])]
    return down, up


def main():
    rep = Report()
    d1, b, x, xs = base()
    down, up = all_rows()
    slope = (c.mc_x(b / 1.1, "Pb") - c.mc_x(b * 1.1, "Pb")) * 10 / (2 * math.log(1.1))
    rep.kv("B required", b, ".4f")
    rep.kv("lead, MC curve (mm)", x, ".2f")
    rep.kv("built from sheets of 1.6 mm (mm)", xs, ".1f")
    rep.kv("mm of lead per unit of ln(dose)", slope, ".2f")
    cum = 1.0
    rep.line("factor on the dose                         x     cumulative   lead mm")
    for i, (n, f) in enumerate(down + up):
        cum *= f
        rep.line(f"{n:38s} {f:6.3f} {cum:10.3f} {math.log(f) * slope:10.2f}")
        if i == len(stack()) - 1:
            rep.kv("  first three together (hand-over key)", cum, ".4f")
        if i == len(down) - 1:
            rep.kv("  all slack: expected dose / goal", cum, ".4f")
            rep.kv("  goal / expected dose", 1 / cum, ".1f")
    rep.line()
    rep.line("dosimeters in the office, wall as built, no third scanner; goal 0.1")
    com = c.P_B * down[0][1] * down[3][1] * up[0][1]
    rep.kv("on the wall, all year, 2.5 m (mSv)", com, ".4f")
    rep.kv("worn by the clerk: x 1/2 x (2.5/3.2)^2 (mSv)", com * down[1][1] * down[2][1], ".4f")
    f = c.r("realistic")["utilization"] * c.b_of(xs / 10) / b * src.body_by_distance()["250"]["all"] / c.FB
    rep.kv("WE 34-8: neighbour full time at 2.5 m, sheets, body, 81 %", f, ".3f")
    rep.save("companion/ch34/expected/l_stack.txt")


if __name__ == "__main__":
    main()
