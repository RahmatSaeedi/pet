"""Lesson 11: enrichment bookkeeping, HEU and LEU in a thermal flux."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    m5, m8 = c.molar("U-235"), c.molar("U-238")
    xs = c.ND["neutron_xs"]["nuclides"]
    sc8 = float(xs["U-238"]["sigma_g"]["value"])
    sf5 = float(xs["U-235"]["sigma_f"]["value"])
    sg5 = float(xs["U-235"]["sigma_g"]["value"])
    i8 = float(xs["U-238"]["I_g"]["value"])
    rows = {}
    for tag, e in (("HEU", float(data.reg("ch27.heu_enrichment_pct"))),
                   ("LEU", float(data.reg("ch27.leu_enrichment_pct")))):
        nr = model.atom_ratio_238_235(e, m5, m8)
        cap = model.captures_per_fission(nr, sc8, sf5, sg5 / sf5)
        # epithermal addition with a 1/E tail and the f of the water-filled
        # trap (Ch 17): I_0/sigma_0 phi_epi/phi_th = I0/(f sigma_0)
        f = float(data.reg("spectra06.f_ratio")[0])
        epi = nr * (i8 / f) / sf5
        rows[tag] = dict(e=e, nr=nr, cap=cap, epi=epi, tot=cap + epi,
                         mass=model.u_mass_per_u235(e))
    return rows, sc8, sf5, i8, f
# [end: solve]


def main():
    rows, sc8, sf5, i8, f = solve()
    r = Report()
    r.line("Lesson 11: enrichment accounting (weight % U-235)")
    r.kv("sigma_c(U-238), 2200 m/s", sc8, ".3f", "b")
    r.kv("sigma_f(U-235), 2200 m/s", sf5, ".1f", "b")
    r.kv("I_c(U-238), infinite dilution", i8, ".0f", "b")
    r.line()
    r.table(["case", "e %", "N238/N235", "U g per g 235", "thermal cap/f",
             "epi add", "total"],
            [[k, v["e"], v["nr"], v["mass"], v["cap"], v["epi"], v["tot"]]
             for k, v in rows.items()],
            ["s", ".2f", ".4f", ".3f", ".5f", ".5f", ".5f"])
    r.line("cap/f = U-238 captures per U-235 fission; thermal term alone is")
    r.line(f"a lower bound; epi add = unshielded resonance term, f = {f:g} (upper)")
    r.line()
    h, l = rows["HEU"], rows["LEU"]
    r.kv("uranium mass LEU / HEU (same U-235)", l["mass"] / h["mass"], ".3f")
    r.kv("U-238 per U-235 atom LEU / HEU", l["nr"] / h["nr"], ".1f")
    r.kv("captures per fission LEU / HEU (thermal)", l["cap"] / h["cap"], ".1f")
    r.save("companion/ch27/expected/l_heu.txt")


if __name__ == "__main__":
    main()
