"""Chapter 9 (v5): the numbers of the story that runs through the lessons.

One thousand fast neutrons go through one generation: in the homogeneous
mixture and in the plate lattice with the four factors, and in the finite core
with the two-group constants, which count every absorption and fission (cold water
and water of lower density). Also: where 1000 neutrons of the published
ANL balance end, mass against atom shares of the meat, the flux left at
the top of the first U-238 resonance, and the size of a bare cube.
No new input: everything comes from the functions the lessons use."""
from __future__ import annotations

import math

from common import (cell_widths, four_factor, mass, meat_anl, model, nu235, p_resonance, reg, sigma_b_equivalence, sigma_p_regions,
                    sigma_pot_u, tau_moderator, thermal_regions, u238_table, uranium_density_of, xi_sigma_v, xs,
                    xs3g)
from homayoun.report import Report, write_csv
from missing import core_count
from we7_inventory import solve as inventory


# [start: tally]
def tally(eta, f, p, eps, p_fnl=1.0, p_tnl=1.0, n0=1000.0):
    """Number of neutrons after each factor, in the order of the neutron's path."""
    rows = [("thermal fission", n0)]
    for name, x in (("fast fission", eps), ("fast leakage", p_fnl), ("resonances", p),
                    ("thermal leakage", p_tnl), ("uranium absorbs", f), ("new neutrons", eta)):
        rows.append((name, rows[-1][1] * x))
    return rows
# [end: tally]


def homogeneous_cell():
    """The four factors of the homogeneous cell (flat flux, homogenized I)."""
    meat = meat_anl("leu")
    tr = thermal_regions(meat)
    w, sa = cell_widths(), tr["sa"]
    f = tr["sa_u"] * w[0] / sum(s * t for s, t in zip(sa, w))
    sb = dilution(meat)
    g = reg("ch09.res_grid")
    i = (model.i_res_homogeneous(u238_table(reg("ch09.fuel_temp_K")), sb,
                                 sigma_pot_u(), int(g[0]), g[1])
         + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625))
    d = four_factor("leu", meat)
    return {"eta": d["eta"], "f": f, "p": p_resonance(meat, i), "eps": d["eps"],
            "I": i, "sb": sb}, d


def dilution(meat):
    """Scattering of everything but U-238 per U-238 atom, whole half cell."""
    s = sigma_p_regions(meat)
    w = cell_widths()
    vals = [s["meat_other"], s["clad"], s["water"], s["extra"]]
    return sum(a * b for a, b in zip(vals, w)) / (meat["N8"] * w[0])


def dip():
    """NR flux over the undisturbed 1/E flux around the first U-238 resonance,
    for the homogeneous cell, the LEU plate lattice (a = 1) and the HEU lattice."""
    e0, s0, gam, _, xi_ = u238_table(reg("ch09.fuel_temp_K"))[0]
    sp = sigma_pot_u()
    tau = {f: tau_moderator(meat_anl(f)) for f in ("leu", "heu")}
    sd = [dilution(meat_anl("leu"))]
    sd += [sigma_b_equivalence(meat_anl(f), model.dancoff_slab(tau[f]))
           for f in ("leu", "heu")]
    es = [6.2 + 0.005 * i for i in range(191)]
    rows = []
    for e in es:
        s_res = s0 * float(model.psi(2.0 * (e - e0) / gam, xi_))
        rows.append([e] + [(sp + b) / (sp + b + s_res) for b in sd])
    top = s0 * float(model.psi(0.0, xi_))
    return rows, sd, [(sp + b) / (sp + b + top) for b in sd]


def main():
    r = Report()
    s, d = homogeneous_cell()
    r.line("One generation of 1000 neutrons, endless lattice")
    a = tally(s["eta"], s["f"], s["p"], s["eps"])
    b = tally(d["eta"], d["f"], d["p"], d["eps"])
    r.table(["after", "homogeneous", "plates"],
            [[x[0], x[1], y[1]] for x, y in zip(a, b) if "leak" not in x[0]],
            ["", ".1f", ".1f"])
    r.kv("absorbed in resonances, homogeneous", a[1][1] - a[3][1], ".1f")
    r.kv("absorbed in resonances, plates", b[1][1] - b[3][1], ".1f")
    r.kv("thermal absorbed outside uranium, homogeneous", a[4][1] - a[5][1], ".1f")
    r.kv("thermal absorbed outside uranium, plates", b[4][1] - b[5][1], ".1f")
    r.kv("uranium absorbs: p of plates, f of homogeneous", b[3][1] * s["f"], ".1f")
    r.line()

    c, e = core_count(), core_count(0.900 / 0.993)
    r.line("1000 neutrons in the core: two-group constants (EIR), ANL buckling")
    r.table(["place", "water 0.993", "water 0.900"],
            [[x[0], x[1], y[1]] for x, y in zip(c, e)], ["", ".1f", ".1f"])
    c, e = dict(c), dict(e)
    for q, w_ in ((c, "0.993"), (e, "0.900")):
        r.kv(f"leakage per 1000 neutrons, {w_}", q["leak fast"] + q["leak thermal"], ".1f")
    r.kv("fissions that make them, 0.993", c["new neutrons"] / nu235(), ".0f")
    r.kv("ANL fresh core, rods out", reg("hrr_anl.keff_leu_fresh"), ".4f")
    r.line()

    r.line("Where 1000 neutrons end, ANL LEU core, end of cycle")
    _, inv = inventory()
    x = inv["leu"]
    for k, lab in (("fuel", "fuel nuclides"), ("poisons", "Xe, Sm, fission products"),
                   ("water_in", "water in the elements"), ("structure", "aluminium"),
                   ("water_out", "water outside the elements"), ("graphite", "graphite")):
        r.kv(lab, 1000 * x[k], ".1f")
    r.kv("leakage from the whole device", 1000 * (1 - x["P_NL"]), ".1f")
    r.kv("outside the fuel region or leaked", 1000 * (x["water_out"] + x["graphite"]
                                                     + 1 - x["P_NL"]), ".0f")
    r.line()

    m = meat_anl("leu")
    gu, gal = uranium_density_of(m), m["NAl"] * mass("Al-27") / model.NA24
    n = m["N5"] + m["N8"] + m["NAl"]
    r.kv("uranium in the meat, g/cm3", gu, ".2f")
    r.kv("aluminium in the meat, g/cm3", gal, ".2f")
    r.kv("uranium share of the mass", gu / (gu + gal), ".3f")
    r.kv("uranium share of the atoms", (m["N5"] + m["N8"]) / n, ".3f")
    r.kv("U-235 share of the atoms", m["N5"] / n, ".3f")
    r.line()

    rows, sd, top = dip()
    r.line("Flux left at the top of the first U-238 resonance (NR)")
    for lab, b, x in zip(("homogeneous LEU cell", "LEU plates", "HEU plates"), sd, top):
        r.kv(f"{lab}, sigma_d = {b:.0f} b", x, ".3f")
    write_csv("diagrams/data/ch09-dip.csv", ["E", "soup", "leu", "heu"], rows)
    r.line()

    g = reg("hrr_xs2g.fuel_leu_bu0")
    two = model.k_two_group_bare(g, reg("hrr.anl_buckling_cm2"))
    m2 = two["tau"] + two["L2"]
    kinf = two["kinf"]
    r.line("Bare cube of the same lattice, k = k_inf/(1 + M2 B2)")
    pts = []
    for side in range(16, 141, 2):
        pts.append((side, kinf / (1 + m2 * 3 * (math.pi / side) ** 2)))
    for side in (20, 30, 40, 60, 100):
        r.kv(f"side {side} cm", kinf / (1 + m2 * 3 * (math.pi / side) ** 2), ".3f")
    write_csv("diagrams/data/ch09-size.csv", ["a", "k"], [list(t) for t in pts])
    r.save("companion/ch09/expected/story.txt")


if __name__ == "__main__":
    main()
