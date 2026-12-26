"""Chapter 9 lesson c (thermal utilization): all thermal cross sections of the
cell from ONE spectrum (A-175).

1. The spectrum program against a known case: water alone, ANL's reflector value.
2. f of the 20 % cell from three consistent sets (2200 m/s; our lattice spectrum;
   Monte Carlo) and from a mixed set (uranium of the lattice, water of the
   reflector), which is the mistake the lesson warns of.
3. The three fuels, and the printed uranium cross sections against ours."""
from __future__ import annotations

import montecarlo as mc
from common import (FUELS, LABEL, anl_water_thermal, cell_widths, eta_anl, extra_vf, meat_anl,
                    model, nu235, other_n, reg, thermal_constants, thermal_cp, thick_water,
                    water_sa_2200, xs, xs3g)
from homayoun.report import Report

MC_FILE = "results-core-box-fuels.txt"


def flat_f(meat, sa5, sa8, sa_w, sa_al):
    """f of the half cell with a uniform flux; also the five products Sigma_a w."""
    w, (vw, va), al = cell_widths(), extra_vf(), other_n()["NAl_clad"] * sa_al
    rows = [(meat["N5"] * sa5 + meat["N8"] * sa8) * w[0], meat["NAl"] * sa_al * w[0],
            al * w[1], sa_w * w[2], (vw * sa_w + va * al) * w[3]]
    return rows[0] / sum(rows), rows


# [start: solve]
def solve():
    meat = meat_anl("leu")
    q, thick = thermal_constants(meat), thick_water()
    al0, g3 = xs("Al-27", "sigma_g"), xs3g("leu")[2]
    sa_thick = anl_water_thermal()[1]
    sets = {
        "all at 2200 m/s": (xs("U-235", "sigma_f") + xs("U-235", "sigma_g"),
                            xs("U-238", "sigma_g"), water_sa_2200(), al0),
        "lattice spectrum (ours)": (q["sa5"], q["sa8"], q["sa_w"], q["sa_al"]),
        "MIXED: lattice U, reflector water": (g3[0], g3[2], sa_thick,
                                              al0 * sa_thick / water_sa_2200())}
    f = {k: (v, *flat_f(meat, *v)) for k, v in sets.items()}
    return q, thick, f
# [end: solve]


def fuels():
    """Three fuels: f, and U-235 absorption ours / Monte Carlo / printed."""
    out = []
    for fu in FUELS:
        meat = meat_anl(fu)
        run = mc.cell_leu() if fu == "leu" else mc.find(MC_FILE, geo="cell", fuel=fu)
        b = mc.balance(run)
        cp = thermal_cp(meat, fu)
        q = cp["regions"]["const"]
        w = cp["regions"]["widths"]
        mean = sum(p * x for p, x in zip(cp["avg"], w)) / sum(w)
        m3 = run["t"][("meat", 3)]
        s_meat = m3["a5"] / m3["flux"] / meat["N5"]
        tot = sum(v["flux"] for (_, g), v in run["t"].items() if g == 3)
        dep = (m3["flux"] / w[0]) / (tot / sum(w))
        eta_own = model.eta_mix(nu235(), meat["N5"], q["sf5"], q["sa5"], meat["N8"], q["sa8"])
        out.append({"fuel": fu, "flat": flat_f(meat, q["sa5"], q["sa8"], q["sa_w"], q["sa_al"])[0],
                    "f": cp["f"], "f_mc": b["f"], "eta_anl": eta_anl(fu, meat), "eta_own": eta_own,
                    "eta_mc": b["eta"], "s_own": q["sa5"], "s_own_cell": q["sa5"] * cp["avg"][0] / mean,
                    "s_mc": s_meat, "s_mc_cell": s_meat * dep, "s_anl": xs3g(fu)[2][0],
                    "inv_v": q["inv_v"]})
    return out


def main():
    q, thick, f = solve()
    r = Report()
    r.line("1. Water alone (thick water): Sigma_a below 0.625 eV, 1/cm")
    s0 = water_sa_2200()
    mesh = {n: s0 * thick_water(n)["inv_v"] for n in (120, 240, 480)}
    r.kv("2200 m/s value", s0, ".5f")
    for n, v in mesh.items():
        r.kv(f"spectrum program, {n} points", v, ".5f")
    err = (mesh[240] - mesh[480]) / 0.75
    r.kv("convergence estimate at 240 points", err / mesh[240], ".1e")
    r.kv("ANL, reflector water", anl_water_thermal()[1], ".5f")
    thick_mc = mc.find(MC_FILE, geo="core")
    r.kv("Monte Carlo, water outside the core", mc.thermal_sigma(thick_mc, "reflwater", "oth"), ".5f")
    r.kv("water of the 20 % cell, program", q["sa_w"], ".5f")
    r.kv("water of the 20 % cell, Monte Carlo",
         mc.thermal_sigma(mc.cell_leu(), "water", "oth"), ".5f")
    r.line()
    r.line("2. f of the 20 % cell with a uniform flux")
    r.table(["cross sections", "sig_a5", "sig_a8", "water Sa", "sig_aAl", "f"],
            [[k, *v[0], v[1]] for k, v in f.items()],
            ["s", ".1f", ".3f", ".5f", ".4f", ".4f"])
    hom = mc.find(MC_FILE, geo="cell", homog="1", skip="10")
    r.kv("Monte Carlo, homogeneous mixture", mc.balance(hom)["f"], ".4f")
    r.line()
    rows = fuels()
    r.line("3. Three fuels: f uniform flux, f collision probability, f Monte Carlo;")
    r.line("   eta of the printed set, of our spectrum, of the Monte Carlo")
    r.table(["fuel", "1/v", "f flat", "f CP", "f MC", "eta ANL", "eta own", "eta MC"],
            [[LABEL[x["fuel"]], x["inv_v"], x["flat"], x["f"], x["f_mc"], x["eta_anl"],
              x["eta_own"], x["eta_mc"]] for x in rows], ["s"] + [".4f"] * 7)
    r.line()
    r.line("   sigma_a of U-235, thermal group (b): averaged with the flux in the")
    r.line("   meat, and with the mean flux of the cell")
    r.table(["fuel", "own meat", "own cell", "MC meat", "MC cell", "printed", "pr/MC meat", "pr/MC cell"],
            [[LABEL[x["fuel"]], x["s_own"], x["s_own_cell"], x["s_mc"], x["s_mc_cell"], x["s_anl"],
              x["s_anl"] / x["s_mc"], x["s_anl"] / x["s_mc_cell"]] for x in rows],
            ["s"] + [".1f"] * 5 + [".3f"] * 2)
    r.line()
    r.kv("total cross section of water, cell / thick (MC)", mc.water_scatter_ratio(), ".3f")
    g3 = {reg_: mc.cell_leu()["t"][(reg_, 3)]["flux"] / t
          for reg_, t in zip(("meat", "clad", "water", "extra"), cell_widths())}
    for reg_ in ("clad", "water", "extra"):
        r.kv(f"thermal flux {reg_} / meat, full Monte Carlo", g3[reg_] / g3["meat"], ".3f")
    r.kv("D of water: ANL thick water", anl_water_thermal()[0], ".3f", "cm")
    r.kv("D of water: in the cell", anl_water_thermal()[0] / mc.water_scatter_ratio(), ".3f", "cm")
    r.save("companion/ch09/expected/thermal_spectrum.txt")


if __name__ == "__main__":
    main()
