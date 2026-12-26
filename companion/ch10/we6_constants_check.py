"""WE 10-6 (M): checking published two-group constants before use.

Three independent checks of the TECDOC-233 data:
  1. k_inf of the fuel rows recomputed from the five constants (EIR Table 4);
  2. each reflector's published two-group row against a collapse of the
     SAME table's five-group data with an infinite-medium spectrum
     (two bounding sources, A-190);
  3. EIR against ANL (App. F-1): k_inf of fresh LEU and the thermal-group
     D and Sigma_a of water and graphite.
Then the consequence of the graphite finding for the slab of WE 10-1.
"""
from __future__ import annotations

import math

from slabcase import mats, thickness
from common import BURNUPS, bz2, data, fuel, graphite, model, water, beryllium
from homayoun.report import Report


# [start: solve]
def solve():
    kin = []
    for key in BURNUPS:
        pub = data.reg(f"hrr_xs2g.fuel_leu_{key}")[7]
        kin.append((key, pub, model.kinf(fuel(key))))
    coll = []
    for name, m in (("water", water()), ("graphite", graphite(False)),
                    ("beryllium", beryllium())):
        sa = data.reg(f"hrr_xs2g.{name}_5g_sa")
        sc = data.reg(f"hrr_xs2g.{name}_5g_scatter")
        res = [model.collapse_infinite(sa, sc, src, 3)
               for src in data.reg("ch10.collapse_sources")]
        coll.append((name, m, res))
    anl_w = data.reg("hrr_xs2g.anl_water_3g")
    anl_g = data.reg("hrr_xs2g.anl_graphite_3g")
    cmp_ = [("k_inf fresh LEU", model.kinf(fuel("bu0")),
             data.reg("hrr_xs2g.anl_kinf_leu_fresh")),
            ("water D2 (cm)", water().D2, anl_w[2]),
            ("water Sa2 (1/cm)", water().Sa2, anl_w[5]),
            ("graphite D2 (cm)", graphite().D2, anl_g[2]),
            ("graphite Sa2 (1/cm)", graphite().Sa2, anl_g[5])]
    f, _ = mats()
    t = thickness()
    sav = {}
    for label, g in (("published", graphite(False)),
                     ("corrected", graphite())):
        gt = model.with_transverse(g, bz2())
        sav[label] = (model.slab_savings_two_group(f, gt, t),
                      math.sqrt(model.lengths(g)[0]))
    return kin, coll, cmp_, sav
# [end: solve]


def main():
    kin, coll, cmp_, sav = solve()
    r = Report()
    r.line("1. k_inf of the fuel rows: published vs recomputed")
    r.table(["row", "published", "recomputed", "rel. diff"],
            [[k, p, c, f"{(c - p) / p:+.1e}"] for k, p, c in kin],
            ["s", ".6f", ".6f", "s"])
    r.line()
    r.line("2. Two-group rows: published vs own five-group collapse")
    r.line("   (sources: all in group 1 | 60 % group 1, 40 % group 2)")
    rows = []
    for name, m, res in coll:
        for q, pub in (("S12", m.S12), ("Sa2", m.Sa2)):
            a, b = res[0][q], res[1][q]
            rows.append([name, q, pub, a, b, pub / (0.5 * (a + b))])
    r.table(["material", "const.", "published", "collapse 1", "collapse 2",
             "pub/mean"], rows, ["s", "s", ".4e", ".4e", ".4e", ".2f"])
    r.line()
    r.line("3. EIR (two-group) against ANL (App. F-1)")
    r.table(["quantity", "EIR", "ANL", "EIR/ANL"],
            [[q, a, b, a / b] for q, a, b in cmp_],
            ["s", ".5g", ".5g", ".3f"])
    r.line()
    r.line("4. Graphite reflector 24.3 cm, slab of WE 10-1")
    for label, (d, l1) in sav.items():
        r.kv(f"{label} S12: savings", d, ".2f", "cm")
        r.kv(f"{label} S12: L1 = sqrt(D1/S_R1)", l1, ".2f", "cm")
    r.save("companion/ch10/expected/we6_constants_check.txt")


if __name__ == "__main__":
    main()
