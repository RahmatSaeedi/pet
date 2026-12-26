"""Lesson sec-ch14-d-products: fission-product chains A = 135 and 149,
independent and cumulative yields (ENDF/B-VIII.0 and JEFF-3.1.1), the
saturation test sigma phi against lambda, and the share of the ANL EOL
neutron balance taken by fission products.

Writes expected/l_products.txt.
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report

import lib_de

DAY = model.DAY


def chain_rows() -> list:
    """Half-lives of the members of the two chains (data, ENSDF)."""
    out = []
    for nuc, unit in (("Te-135", "s"), ("I-135", "h"), ("Xe-135m", "min"),
                      ("Xe-135", "h"), ("Nd-149", "h"), ("Pm-149", "h")):
        out.append((nuc, data.half_life(nuc, unit), unit))
    return out


def yield_rows() -> list:
    """(product, kind, ENDF U-235, JEFF U-235, ENDF Pu-239)."""
    rows = []
    for prod, kind in (("Te-135", "cum"), ("I-135", "ind"), ("I-135", "cum"),
                       ("Xe-135m", "ind"), ("Xe-135", "ind"),
                       ("Xe-135", "cum"), ("Nd-149", "cum"), ("Pm-149", "cum"),
                       ("Sm-149", "ind"), ("Sm-149", "cum")):
        rows.append((prod, kind, c.fy("U-235", prod, kind),
                     c.fy("U-235", prod, kind, "jeff"),
                     c.fy("Pu-239", prod, kind)))
    return rows


# [start: solve]
def saturation_test(phi: float, cycle_d: float) -> list:
    """For each absorbing fission product: thermal-group sigma
    (Westcott-ratio teaching rule), burnout rate sigma phi, decay
    constant, and the fraction of the atoms
    that would be burnt (not decayed) at equilibrium; plus sigma phi times
    one benchmark cycle (how far from equilibrium after one cycle)."""
    rows = []
    for nuc in ("Xe-135", "Sm-149", "Sm-151", "Rh-105", "Eu-155",
                "Gd-155", "I-135", "Pm-149"):
        s3 = c.sigma_thermal(nuc)                       # barn
        burn = s3 * model.BARN * phi                    # 1/s
        stable = nuc in ("Sm-149", "Gd-155")
        hl = None if stable else data.half_life(nuc, "s")
        lam = model.lam(hl) if hl else 0.0
        share = burn / (burn + lam)
        rows.append((nuc, s3, burn, lam, share, (burn + lam) * cycle_d * DAY))
    return rows
# [end: solve]


def main():
    inp = lib_de.xe_inputs("bol")
    r = Report()
    r.line("Members of the A = 135 and A = 149 chains (ENSDF half-lives)")
    for nuc, hl, unit in chain_rows():
        r.kv(nuc, hl, ".4g", unit)
    r.line()
    r.line("Fission yields per fission (thermal neutrons)")
    r.table(["product", "kind", "ENDF U-235", "JEFF U-235", "ENDF Pu-239"],
            [list(x) for x in yield_rows()], ["", "", ".5f", ".5f", ".5f"])
    te = c.fy("U-235", "Te-135", "cum")
    i_ind = c.fy("U-235", "I-135", "ind")
    r.kv("cum Te-135 + ind I-135", te + i_ind, ".5f")
    r.kv("cum I-135 (evaluated)", c.fy("U-235", "I-135", "cum"), ".5f")
    gI, gX = c.xe_yields("U-235")
    r.kv("gamma_I, gamma_X (Xe not via I)", f"{gI:.5f}, {gX:.5f}")
    r.kv("gamma_X / gamma_I", gX / gI, ".4f")
    # the two yield mistakes of the pitfall box, as factors on X_eq
    xe_cum = c.fy("U-235", "Xe-135", "cum")
    xe_ind = c.fy("U-235", "Xe-135", "ind")
    r.kv("Sm-149 independent yield", c.fy("U-235", "Sm-149", "ind"), ".2e")
    r.kv("total gamma with gamma_X = cum Xe", gI + xe_cum, ".5f")
    r.kv("  X_eq factor vs correct", (gI + xe_cum) / (gI + gX), ".3f")
    r.kv("total gamma without Xe-135m", gI + xe_ind, ".5f")
    r.kv("  X_eq change vs correct", (gI + xe_ind) / (gI + gX) - 1, "+.4f")
    r.line()
    import l_burnup
    cyc = l_burnup.units_table(l_burnup.energy_inputs())["step_fpd"]
    r.line(f"Saturation test at phi = {inp['phi']:.4e} (ANL BOL core)")
    r.table(["nuclide", "sigma3 b", "sig*phi 1/s", "lambda 1/s",
             "burnt", "rate*40d"],
            [list(x) for x in saturation_test(inp["phi"], cyc)],
            ["", ".4g", ".3e", ".3e", ".4f", ".3g"])
    r.line(f"rate*40d = (sigma phi + lambda) x {cyc:.2f} d (one benchmark step)")
    r.line()
    bal = c.anl_balance_eol()["abs"]
    r.line("ANL EOL neutron balance: share of all absorbed-plus-leaked")
    for k in ("Xe-135", "Sm-149", "FPE", "FPT"):
        r.kv(k, bal[k], ".5f")
    r.kv("lumped FPE + FPT", bal["FPE"] + bal["FPT"], ".5f")
    r.kv("all fission products", bal["Xe-135"] + bal["Sm-149"] + bal["FPE"]
         + bal["FPT"], ".5f")
    r.save("companion/ch14/expected/l_products.txt")


if __name__ == "__main__":
    main()
