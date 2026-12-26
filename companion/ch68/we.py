r"""Worked examples 68-1 (N), 68-2 (E), 68-3 (D): the programs behind the three examples."""
import math

import common as c
import inventory as inv
import l_twowalls as z
import model as m
import plan

if __name__ == "__main__":
    # [start: we1]
    # ---- WE 68-1 (N): decay of an inventory, the irradiation tubes
    r = c.Report()
    r.line("WE 68-1: the irradiation tubes (500 kg of steel) after 30 a")
    g = inv.COMP["tubes"]["mass_kg"] * 1000.0
    x0, x1 = inv.component("tubes", 0.0), inv.component("tubes", 30.0)
    rows = [[n, x0[n], c.half_a(n), 30.0 / c.half_a(n), 0.5 ** (30.0 / c.half_a(n)), x1[n], x1[n] * g / 1e12] for n in x0]
    r.table(["nuclide", "Bq/g now", "T1/2 a", "halvings", "left", "Bq/g 30 a", "TBq 30 a"], rows, ["s", ".3g", ".4g", ".3g", ".3g", ".3g", ".3g"])
    t0, t1 = sum(x0.values()), sum(x1.values())
    r.kv("all, Bq/g now", t0, ".4g")
    r.kv("all, Bq/g after 30 a", t1, ".4g")
    r.kv("all falls by", t0 / t1, ".1f")
    r.kv("cobalt falls by", x0["Co-60"] / x1["Co-60"], ".1f")
    r.kv("Ni-63 share of all after 30 a", x1["Ni-63"] / t1, ".3f")
    c.save(r, "we1")
    # [end: we1]

    # [start: we2]
    # ---- WE 68-2 (E): parametric cost, other inputs than the lesson
    r = c.Report()
    r.line("WE 68-2: another table: work left 0.60 after 20 a, rate 0.03")
    w, rt, t = 0.60, 0.03, 20.0
    r.kv("present-value factor", (1 + rt) ** -t, ".4f")
    r.kv("annuity factor", z.annuity(rt, t), ".3f", "a")
    rows = []
    for s in (0.01, 0.04):
        rows.append([s, z.bill(w, s, rt, t), z.bill(w, s, 0.0, t), z.bill(1.0, s, rt, t)])
    r.table(["guard/a", "both", "decay alone", "interest alone"], rows, [".2f", ".4f", ".4f", ".4f"])
    c.save(r, "we2")
    # [end: we2]

    # [start: we3]
    # ---- WE 68-3 (D): waste volumes of another drawing
    r = c.Report()
    r.line("WE 68-3: 40 m2 of wall, index 500 (all Eu-152), 2 t of steel")
    area, s0, steel = 40.0, 500.0, 2.0
    f = math.exp(-z.LEU * 30.0)
    rows = []
    for nm, s in (("today", s0), ("after 30 a", s0 * f), ("a tenth of Eu today", s0 / 10.0)):
        d = z.L68 * math.log(s)
        t_ = area * d / 100.0 * c.RHO_CONC
        v = t_ / (c.RHO_CONC * plan.PACK["concrete_rubble"])
        vs = steel / (c.RHO_STEEL * plan.PACK["steel_in_container"])
        rows.append([nm, s, d, t_, v, vs, v + vs])
    r.table(["case", "index", "cm", "t conc", "m3 conc", "m3 steel", "m3 all"], rows, ["s", ".1f", ".1f", ".1f", ".1f", ".2f", ".1f"])
    c.save(r, "we3")
    # [end: we3]
