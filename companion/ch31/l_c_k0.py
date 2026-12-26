"""Lesson c-k0: the k0 factor built from nuclear data, Q0, and how the
analyte/comparator ratio depends on f at the Chapter 26 positions.
Output: expected/l_c_k0.txt
"""
from __future__ import annotations

import common as c
from common import Report, data, m

PRODUCTS = ["Co-60", "Mn-56", "Mo-99", "Zn-65"]
POSITIONS = ["pneumatic_tube", "graphite_row", "flux_trap_average", "in-core_fuel_avg"]


# [start: k0]
def k0_table():
    au = c.analyte("Au-198")
    rows = []
    for p in PRODUCTS:
        a = c.analyte(p)
        rows.append([p, a["M"], a["th"], a["gam"], a["s0"], a["i0"],
                     m.q0_of(a["s0"], a["i0"]), c.k0(p)])
    return au, rows
# [end: k0]


def dlnw_dlnf(f, q0_au, q0_x):
    """d ln[(f+Q0_Au)/(f+Q0_x)] / d ln f."""
    return f / (f + q0_au) - f / (f + q0_x)


def main():
    rep = Report()
    au, rows = k0_table()
    rep.line("k0,Au(x) = M_Au th_x g_x s0_x / (M_x th_Au g_Au s0_Au), from data")
    rep.line(f"comparator Au-198: M {au['M']:.5f}, th {au['th']:g}, "
             f"gamma(411.8) {au['gam']:.4f}")
    rep.line(f"  s0 {au['s0']:g} b, I0 {au['i0']:g} b, "
             f"Q0 {m.q0_of(au['s0'], au['i0']):.3f}")
    rep.table(["product", "M g/mol", "theta", "gamma", "s0 b", "I0 b", "Q0",
               "k0,Au"], rows,
              ["s", ".4f", ".5f", ".4f", ".3f", ".2f", ".3f", ".4e"])
    rep.line()
    q_au = m.q0_of(au["s0"], au["i0"])
    rep.line("(f + Q0_Au)/(f + Q0_x) and d ln w/d ln f at four positions (alpha = 0)")
    tab, tab2 = [], []
    for pn in POSITIONS:
        pos = c.position(pn)
        row, row2 = [pn, pos["f"]], [pn, pos["f"]]
        for p in PRODUCTS:
            a = c.analyte(p)
            q = m.q0_of(a["s0"], a["i0"])
            row.append((pos["f"] + q_au) / (pos["f"] + q))
            row2.append(dlnw_dlnf(pos["f"], q_au, q))
        tab.append(row)
        tab2.append(row2)
    rep.table(["position", "f"] + PRODUCTS, tab, ["s", ".1f"] + [".4f"] * 4)
    rep.line()
    rep.line("slope d ln w / d ln f (error in w per relative error in f)")
    rep.table(["position", "f"] + PRODUCTS, tab2, ["s", ".1f"] + ["+.4f"] * 4)
    rep.line()
    rep.line("thermal share of the rate, 1/(1 + Q0/f), g = 1")
    rows = []
    for pn in POSITIONS:
        pos = c.position(pn)
        rows.append([pn, pos["f"]] + [1 / (1 + m.q0_of(c.analyte(p)["s0"], c.analyte(p)["i0"]) / pos["f"])
                                       for p in ["Au-198"] + PRODUCTS])
    rep.table(["position", "f", "Au", "Co", "Mn", "Mo", "Zn"], rows,
              ["s", ".1f"] + [".4f"] * 5)
    rep.save("companion/ch31/expected/l_c_k0.txt")


if __name__ == "__main__":
    main()
