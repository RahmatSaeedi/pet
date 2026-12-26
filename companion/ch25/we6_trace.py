"""WE 25-6 (A): impurity activation from trace elements in a 1 g Yb target
(indirect Lu-177 route), at EOB, at delivery, with a hand check of Co-60 and
a cooling-time study. Output: expected/we6_trace.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
from l_f_trace import TRACES, trace_activity


def main():
    sc = c.yb_scenario()
    a = c.yb_atoms(sc)
    net = c.yb_network(sc)
    n = net.advance([a["n176"], 0, 0, a["n174"], 0, 0], sc["t_irr"], True)
    lam = sc["lam177"]
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * c.HOUR
    a_eob = n[2] * lam
    a_del = net.advance(n, t_del, False)[2] * lam
    ppm = c.reg("trace_ppm")
    r = Report()
    r.kv("Lu-177 at EOB (1 g Yb)", a_eob / 1e9, ".1f", "GBq")
    r.kv("Lu-177 at delivery (+60 h)", a_del / 1e9, ".1f", "GBq")
    r.line()
    rows = []
    for el, nuc, prod, th in TRACES:
        eob = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th, sc["t_irr"])
        d = eob * math.exp(-m.lam(prod) * t_del)
        rows.append([prod, ppm[el], eob / 1e6, d / 1e6, d / a_del * 1e6,
                     eob / a_eob * 1e6])
    r.table(["product", "ppm", "EOB MBq", "deliv MBq", "ppm of Lu @del",
             "ppm of Lu @EOB"], rows, ["s", ".3g", ".3e", ".3e", ".3e", ".3e"])
    r.line("last two columns: impurity activity / Lu-177 activity x 1e6")
    r.line()
    # hand check of Co-60 by the small-lambda form  A = N R t lambda
    s0, i0, g = c.xsd("Co-59")
    rate = m.rate_capture(s0, i0, g, c.pos("trap"))
    n_co = ppm["Co"] * 1e-6 * sc["mass_mg"] * 1e-3 * c.NA / m.element_weight("Co")
    lam_co = m.lam("Co-60")
    hand = n_co * rate * sc["t_irr"] * lam_co
    full = trace_activity(ppm["Co"], sc["mass_mg"], "Co", "Co-59", "Co-60", 1.0,
                          sc["t_irr"])
    r.kv("Co-59 atoms", n_co, ".4e")
    r.kv("rate per Co-59 atom", rate, ".4e", "1/s")
    r.kv("Co-60 EOB, small-lambda form N R t lambda", hand / 1e6, ".5f", "MBq")
    r.kv("Co-60 EOB, exact two-step", full / 1e6, ".5f", "MBq")
    r.line()
    r.line("Cooling before delivery: impurity / Lu-177 (x 1e6)")
    rows = []
    for cool in (0, 12, 24, 48, 96):
        row = [cool]
        a_lu = net.advance(n, cool * c.HOUR, False)[2] * lam
        for el, nuc, prod, th in TRACES:
            eob = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th,
                                 sc["t_irr"])
            row.append(eob * math.exp(-m.lam(prod) * cool * c.HOUR) / a_lu * 1e6)
        rows.append(row)
    r.table(["cool h"] + [t[2] for t in TRACES], rows,
            [".0f", ".3e", ".3e", ".3e", ".3e", ".3e"])
    r.save("companion/ch25/expected/we6_trace.txt")


if __name__ == "__main__":
    main()
