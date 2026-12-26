"""Lesson f-trace: activation of trace elements in the target, per unit of
product activity, at EOB and at delivery. Output: expected/l_f_trace.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data

# element, target nuclide, product, atomic-weight element, abundance of the
# target nuclide (1 for the mono-isotopic elements)
TRACES = [("Co", "Co-59", "Co-60", 1.0), ("Zn", "Zn-64", "Zn-65", None),
          ("Mn", "Mn-55", "Mn-56", 1.0), ("Au", "Au-197", "Au-198", 1.0),
          ("Al", "Al-27", "Al-28", 1.0)]
# products whose own thermal capture is not small: Au-198, 26 000 b (Bell,
# Graham and Yaffe 1955; data/nuclear.d/ch18.yml, used by Chapter 18)
BURNT_PRODUCTS = ("Au-198",)


# [start: solve]
def trace_activity(ppm, mass_mg, el, nuc, prod, theta, t_s, position="trap",
                   burn=True):
    """Activity (Bq) of `prod` at the end of t_s from `ppm` of element `el`
    (by mass) in a target whose element mass is mass_mg. The removal rate of
    the product is lambda + sigma phi_th for the products of BURNT_PRODUCTS
    (gold) and lambda for the others."""
    n_el = ppm * 1e-6 * mass_mg * 1e-3 * c.NA / m.element_weight(el)
    n_t = n_el * (data.abundance(nuc) if theta is None else theta)
    s0, i0, g = c.xsd(nuc)
    r = m.rate_capture(s0, i0, g, c.pos(position))
    lam = m.lam(prod)
    a = lam
    if burn and prod in BURNT_PRODUCTS:
        a = lam + m.xs(prod) * c.BARN * c.pos(position)["phi_th"]
    return float(m.two_step(n_t, r, r, a, t_s)) * lam
# [end: solve]


def main():
    sc = c.lu_direct()
    a = c.lu_atoms(sc)
    n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    a_lu = n[2] * sc["lam177"]
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * c.HOUR
    ppm = c.reg("trace_ppm")
    r = Report()
    r.kv("Lu-177 at EOB (10 mg Lu, 60 %, 7 d)", a_lu / 1e9, ".1f", "GBq")
    r.kv("Lu-177 at delivery (+60 h)", a_lu * math.exp(-sc["lam177"] * t_del) / 1e9,
         ".1f", "GBq")
    r.line()
    rows = []
    for el, nuc, prod, th in TRACES:
        a_eob = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th, sc["t_irr"])
        lam = m.lam(prod)
        a_del = a_eob * math.exp(-lam * t_del)
        lu_del = a_lu * math.exp(-sc["lam177"] * t_del)
        rows.append([prod, ppm[el], data.half_life(prod, "d"), a_eob / 1e6,
                     a_del / 1e6, a_del / lu_del * 1e9 / 1e3])
    r.table(["product", "ppm", "T1/2 d", "EOB MBq", "deliv MBq", "kBq/GBq"],
            rows, ["s", ".3g", ".4g", ".3e", ".3e", ".3e"])
    r.line("kBq of the impurity per GBq of Lu-177, both at delivery (60 h);")
    r.line("ppm = mass fraction of the element in the target element")
    r.line()
    r.line("Same impurities in the CORE position (3.1e13 phi_th, f = 5.4)")
    rows = []
    for el, nuc, prod, th in TRACES:
        a_t = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th,
                             sc["t_irr"], "trap")
        a_c = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th,
                             sc["t_irr"], "core")
        rows.append([prod, a_c / a_t])
    r.table(["product", "core / trap"], rows, ["s", ".4f"])
    r.line()
    r.line("Au-198 burns: sigma 26 000 b (Bell, Graham, Yaffe 1955)")
    lam = m.lam("Au-198")
    r.kv("lambda", lam, ".3e", "1/s")
    r.kv("sigma phi_th, trap", m.xs("Au-198") * c.BARN * c.pos("trap")["phi_th"],
         ".3e", "1/s")
    r.kv("sigma phi_th, core", m.xs("Au-198") * c.BARN * c.pos("core")["phi_th"],
         ".3e", "1/s")
    for q in ("trap", "core"):
        on, off = (trace_activity(ppm["Au"], sc["mass_mg"], "Au", "Au-197",
                                  "Au-198", 1.0, sc["t_irr"], q, k)
                   for k in (True, False))
        r.kv(f"EOB with / without burn-up, {q}", on / off, ".3f")
    r.save("companion/ch25/expected/l_f_trace.txt")


if __name__ == "__main__":
    main()
