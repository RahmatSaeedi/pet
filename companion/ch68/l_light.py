r"""Lesson d-light: aluminium, graphite and beryllium: one nuclide each, three different clocks."""
import math

import common as c
import inventory as inv
import model as m
import plan

REFS = plan.refs()
GRID = c.A("deferral_grid")

if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson d-light: Al-6061 box, graphite and beryllium")
    rows = []
    for t in GRID:
        a = inv.component("reflbox", t)["Co-60"]
        g = inv.component("graphite", t)["C-14"]
        b = inv.component("beryllium", t)["H-3"]
        rows.append([t, a, a / REFS["Co-60"], g, g / REFS["C-14"], b, b / REFS["H-3"]])
    r.table(["T a", "Al Co-60", "S_Al", "gr C-14", "S_gr", "Be H-3", "S_Be"], rows,
            [".0f"] + [".2e"] * 6)
    r.line()
    r.kv("Chapter 24 H-3 per cm3 after 10 a (reflector)", float(c.read_row(c.C24_BE, "10.00")[2]), ".3e", "1/cm3")
    r.kv("Chapter 24 H-3 per cm3 after 5 a", float(c.read_row(c.C24_BE, "5.00")[2]), ".3e", "1/cm3")
    r.kv("Be density (Ch 24)", c.RHO_BE, ".2f", "g/cm3")
    r.kv("Be piece volume at 370 kg", 370e3 / c.RHO_BE, ".3e", "cm3")
    r.kv("tritium in the Be set, shutdown", inv.component("beryllium")["H-3"] * 370e3 / 1e12, ".3e", "TBq")
    n10, n40, fbe = inv.be_tritium_extension()
    r.kv("H-3 per cm3 extended to 40 a (constant production)", n40, ".3e", "1/cm3")
    r.kv("  the 10 a row is low by this factor", fbe, ".2f")
    r.line()
    n_n = m.atoms_per_kg(20e-6, inv.AWT["N"], inv.N14_AB) / 1000.0
    g_base = inv.component("graphite")["C-14"]
    n_c13 = m.atoms_per_kg(1.0, inv.AWT["C"], inv.C13_AB) / 1000.0
    r.kv("C-13 atoms per g of graphite", n_c13, ".3e")
    r.kv("atoms x cross section, C-13 (b)", n_c13 * inv.XS["c13_ng_b"], ".3e")
    r.kv("atoms x cross section, N-14 (b)", n_n * inv.XS["n14_np_b"], ".3e")
    r.kv("N-14 atoms per g of graphite (20 wppm)", n_n, ".3e")
    r.kv("graphite N-14(n,p) rate per atom", m.rate_per_atom(inv.XS["n14_np_b"], inv.pos_of("graphite")["phi_th"]), ".3e", "1/s")
    r.kv("fraction of N-14 converted in the life", m.rate_per_atom(inv.XS["n14_np_b"], inv.pos_of("graphite")["phi_th"]) * inv.DUTY_EXACT * inv.LIFE_S, ".4f")
    r.line()
    rows = []
    for ppm in (0.0, 2.0, 5.0, 10.0, 20.0, 80.0):
        saved = dict(inv.IMP)
        inv.IMP["n_wppm_graphite"] = ppm
        g = inv.component("graphite")["C-14"]
        inv.IMP.clear(); inv.IMP.update(saved)
        rows.append([ppm, g, g / g_base, g / REFS["C-14"], m.waste_class(g / REFS["C-14"], plan.DEC)])
    r.table(["N wppm", "C-14 Bq/g", "/ base", "S", "class"], rows, [".1f", ".3e", ".3f", ".3e", "s"])
    r.line()
    rows = []
    for ppm in (1.0, 10.0, 100.0):
        saved = dict(inv.IMP)
        inv.IMP["co_wppm_Al6061"] = ppm
        a = inv.component("reflbox")["Co-60"]
        inv.IMP.clear(); inv.IMP.update(saved)
        t_class = math.log2(a / REFS["Co-60"] / plan.DEC[2]) * c.half_a("Co-60") if a / REFS["Co-60"] > plan.DEC[2] else 0.0
        rows.append([ppm, a, t_class])
    r.table(["Co wppm in Al", "Co-60 Bq/g", "a to S=1e4"], rows, [".0f", ".3e", ".1f"])
    r.line()
    g0 = inv.component("graphite")["C-14"] / REFS["C-14"]
    r.kv("C-14 alone: S at shutdown", g0, ".3e")
    r.kv("C-14 alone: time to S = class D/C boundary", math.log2(g0 / plan.DEC[2]) * c.half_a("C-14"), ".0f", "a")
    c.save(r, "l_light")
