r"""Lesson d-inventory: the activation inventory of each component at final shutdown."""
import common as c
import inventory as inv
import model as m

r = c.Report()
r.line("Lesson d-inventory: Bq/g of each component at final shutdown")
r.kv("Co-59 sigma0 (book, a)", c.SIG_CO, ".2f", "b")
r.kv("Co-59 I0 (book, a)", c.I0_CO, ".1f", "b")
r.kv("Fe-54(n,p) fission-averaged (Ch 18)", c.SIG_FE54P_MB, ".2f", "mb")
r.kv("Fe-54 abundance (ENSDF)", inv.FE54_AB * 100, ".3f", "%")
r.kv("Ni-62 abundance (CIAAW)", inv.NI62_AB * 100, ".4f", "%")
r.kv("304L Co mass fraction", inv.steel_mass_fractions()["Co"] * 1e6, ".0f", "wppm")
r.kv("304L Fe mass fraction (balance)", inv.steel_mass_fractions()["Fe"], ".4f")
r.line()
rows = []
tot = {}
for n, comp in inv.COMP.items():
    pos = inv.pos_of(n)
    inx = inv.component(n)
    for nuc, a in inx.items():
        tbq = a * comp["mass_kg"] * 1000.0 / 1e12
        tot[nuc] = tot.get(nuc, 0.0) + tbq
        rows.append([n, nuc, pos["phi_th"], a, tbq])
r.table(["part", "nuclide", "phi_th", "Bq/g", "TBq part"], rows, ["s", "s", ".2e", ".3e", ".3e"])
r.line()
allsum = sum(tot.values())
r.table(["nuclide", "TBq total", "share"], [[k, v, v / allsum] for k, v in sorted(tot.items(), key=lambda x: -x[1])],
        ["s", ".3e", ".4f"])
r.kv("total activity at shutdown", allsum, ".3e", "TBq")
r.line()
# neglect of Ni-58 depletion and of the epithermal part for the four thermal cross sections
phi = inv.pos_of("grid")["phi_th"]
flu = phi * inv.DUTY_EXACT * inv.LIFE_S
r.kv("grid thermal fluence in the life", flu, ".3e", "n/cm2")
r.kv("sigma Ni-58 x fluence (depletion)", inv.NI["Ni58_g"] * 1e-24 * flu, ".4f")
r.kv("Ni-63: sigma x fluence", inv.XS["ni62_ng_b"] * 1e-24 * flu, ".4f")
r.kv("Ni-59 burn-out: sigma_abs x fluence", (inv.NI["Ni59_g"] + inv.NI["Ni59_a"] + inv.NI["Ni59_p"]) * 1e-24 * flu, ".3f")
c.save(r, "l_inventory")
