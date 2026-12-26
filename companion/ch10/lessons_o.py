"""Chapter 10 extra-example hand checks (WE 10-6 and WE 10-11).

  lesson_o_collapse.txt  five-group -> two-group collapse of water and
                         graphite by forward substitution, upscatter
                         neglected (the hand version of WE 10-6)
  lesson_o_sens.txt      relative sensitivities of the trap ratio and of k
                         to the four water constants (central differences,
                         +-2 %), and the first-order 1-sigma for 5 % each
                         (the hand version of WE 10-11)
"""
from __future__ import annotations

import math

from common import data, hrr_solve, model, trap_radius_one_position, water
from homayoun.report import Report


# [start: collapse]
def collapse_no_upscatter(name: str) -> dict:
    """Source 1 in group 1; groups 1-3 fast, 4-5 thermal; solved from the
    top group down, upscatter from groups 4-5 into group 3 neglected."""
    sa = data.reg(f"hrr_xs2g.{name}_5g_sa")
    sc = data.reg(f"hrr_xs2g.{name}_5g_scatter")

    def tr(a, b):
        return sum(v for fr, to, v in sc if fr == a and to == b)

    out = [sum(v for fr, _, v in sc if fr == g) for g in (1, 2, 3)]
    p1 = 1.0 / (sa[0] + out[0])
    p2 = tr(1, 2) * p1 / (sa[1] + out[1])
    p3 = (tr(1, 3) * p1 + tr(2, 3) * p2) / (sa[2] + out[2])
    fast = p1 + p2 + p3
    down = sum((tr(g, 4) + tr(g, 5)) * p for g, p in ((1, p1), (2, p2),
                                                      (3, p3)))
    absf = sa[0] * p1 + sa[1] * p2 + sa[2] * p3
    return dict(p=(p1, p2, p3), fast=fast, down=down, absf=absf,
                s12=down / fast, sa1=absf / fast)
# [end: collapse]


def ratio(m):
    return m["phi2_centre"] / m["phi2_fuel"]


def sensitivities(h=0.2, step=0.02):
    rt = trap_radius_one_position()
    _, m0 = hrr_solve(rt, h=h)
    out = []
    for key in ("D1", "D2", "Sa2", "S12"):
        vals = []
        for s in (1 + step, 1 - step):
            w = water()
            w = model.replace(w, **{key: getattr(w, key) * s})
            _, m = hrr_solve(rt, refl=w, trap=w, h=h)
            vals.append((ratio(m), m["k"]))
        sr = (math.log(vals[0][0]) - math.log(vals[1][0])) / (2 * step)
        sk = (math.log(vals[0][1]) - math.log(vals[1][1])) / (2 * step)
        out.append((key, sr, sk))
    return m0, out


def main():
    r = Report()
    r.line("Five-group collapse by hand: source 1 in group 1, upscatter")
    r.line("neglected; S12 = down-scatter into groups 4-5 / fast flux")
    rows = []
    for name in ("water", "graphite"):
        c = collapse_no_upscatter(name)
        rows.append([name, *c["p"], c["fast"], c["down"], c["s12"]])
    r.table(["material", "phi1", "phi2", "phi3", "fast", "down", "S12"],
            rows, ["s", ".4f", ".4f", ".4f", ".3f", ".5f", ".4e"])
    r.line("check: removal x fast flux = 1 (the source), so")
    r.line("S12 = (1 - fast absorption) / fast flux")
    r.save("companion/ch10/expected/lesson_o_collapse.txt")

    m0, sens = sensitivities()
    sd = data.reg("ch10.xs_rel_unc")
    r = Report()
    r.line("Relative sensitivities to the water constants (trap and")
    r.line("reflector together), central differences +-2 %, mesh 0.2 cm")
    r.kv("base ratio (centre / fuel phi2)", ratio(m0), ".5f")
    r.kv("base k", m0["k"], ".5f")
    r.table(["constant", "S(ratio)", "S(k)"], [list(x) for x in sens],
            ["s", "+.4f", "+.4f"])
    s_r = sd * math.sqrt(sum(x[1] ** 2 for x in sens))
    s_k = sd * math.sqrt(sum(x[2] ** 2 for x in sens))
    r.kv("first order, 5 % each: sd(ratio)/ratio", s_r, ".4f")
    r.kv("first order, 5 % each: sd(k)/k", s_k, ".5f")
    r.save("companion/ch10/expected/lesson_o_sens.txt")


if __name__ == "__main__":
    main()
