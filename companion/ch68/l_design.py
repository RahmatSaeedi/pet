r"""Lesson h-design: what a choice made today is worth, in years of waiting and in tonnes."""
import math

import common as c
import inventory as inv
import l_twowalls as z
import model as m
import plan

A_RHO = plan.CON["area_m2"] * plan.CON["active_fraction"] * c.RHO_CONC / 100.0     # t per cm of depth


def years(nuc, factor):
    """Years of waiting that divide the activity of one nuclide by `factor`."""
    return math.log2(factor) * c.half_a(nuc)


def wait_for(target):
    """Year at which the sum of ratios of the base wall has fallen to `target`."""
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if z.index(z.CO, z.EU, mid) > target else (lo, mid)
    return hi


S0 = z.index(z.CO, z.EU, 0.0)
LEVERS = [("ordinary, 100 cm water", 1.0), ("traces / 10", 10.0), ("water + 25 cm", math.exp(25.0 / c.WATER_RELAX_CM)),
          ("water + 50 cm", math.exp(50.0 / c.WATER_RELAX_CM)), ("both: traces / 10, + 25 cm", 10.0 * math.exp(25.0 / c.WATER_RELAX_CM)),
          ("traces / 100", 100.0)]


def row(name, f):
    s = S0 / f
    d = z.L68 * math.log(s) if s > 1 else 0.0
    return [name, f, s, d, d * A_RHO, wait_for(s)]


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson h-design: choices of today against years of waiting")
    r.kv("tonnes of concrete per cm of depth", A_RHO, ".3f", "t/cm")
    r.table(["concrete choice", "index /", "index", "depth cm", "t", "= wait a"], [row(*x) for x in LEVERS], ["s", ".1f", ".4g", ".1f", ".1f", ".1f"])
    r.line()
    r.kv("steel with a tenth of the cobalt = waiting", years("Co-60", 10.0), ".1f", "a")
    r.kv("steel with a hundredth = waiting", years("Co-60", 100.0), ".1f", "a")
    r.kv("Eu-152 alone, a tenth = waiting", math.log2(10.0) * c.EU_HALF_A, ".1f", "a")
    r.kv("half the mass = waiting", "never, while the index is above 1")
    r.kv("metal and moderator mass", sum(v["mass_kg"] for v in inv.COMP.values()) / 1000.0, ".2f", "t")
    c.save(r, "l_design")
