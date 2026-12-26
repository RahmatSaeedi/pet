"""Chapter 9 lesson c: what the four factors do not count.

1. Where 1000 fission neutrons are absorbed in the endless LEU plate lattice
   (Monte Carlo tallies, results-cell.txt) and how many new neutrons each place gives.
2. The four-factor k_inf of the chapter carried, line by line, to the Monte Carlo
   k_inf. A neutron absorbed above 0.625 eV costs eta f (what it would have given
   as a thermal neutron) and gives what it gives.
3. The U-235 line by hand from the printed epithermal cross sections.
4. 1000 neutrons of the benchmark core from the two-group constants: one model,
   every absorption and fission counted."""
from __future__ import annotations

import montecarlo as mc
from common import (anl_kinf, four_factor, leakage, meat_anl, nu235, reg, with_u235, xs3g)
from homayoun.report import Report


def hand_u235(d, meat):
    """Epithermal U-235 absorptions per 1000 neutrons from the printed ratio."""
    g = xs3g("leu")[1]
    ratio = meat["N5"] * g[0] / (meat["N8"] * g[2])
    u8 = 1000 * d["eps"] * (1 - d["p"])
    u5 = ratio * u8
    new = u5 * nu235() * g[1] / g[0]
    lost = u5 * d["eta"] * d["f"]
    return {"ratio": ratio, "fis": g[1] / g[0], "alpha": g[0] / g[1] - 1, "u8": u8, "u5": u5,
            "new": new, "lost": lost, "net": new - lost, "rel": (new - lost) / (1000 * d["k"])}


# [start: solve]
def solve():
    meat = meat_anl("leu")
    d, b = four_factor("leu", meat), mc.balance(mc.cell_leu())
    n, ef = 1000.0, b["eta"] * b["f"]
    k4 = n * d["k"]
    u8 = n * d["eps"] * (1 - d["p"])
    lines = [("thermal spectrum: f, eta of the MC", k4 * (ef / (d["eta"] * d["f"]) - 1)),
             ("U-235, epithermal", n * (b["new_epi"] - b["epi_u5"] * ef)),
             ("U-238, epithermal: counted too few", (u8 - n * b["epi_u8"]) * ef),
             ("other nuclei, epithermal", -n * b["epi_other"] * ef),
             ("above 5.53 keV, all nuclei",
              n * (b["new_fast"] - (b["fast"] + d["eps"] - 1 - b["n2n"]) * ef))]
    return d, b, k4, lines, hand_u235(d, meat), with_u235(d, meat)
# [end: solve]


def core_count(s: float = 1.0):
    """1000 neutrons born in the bare-equivalent core, two-group EIR constants."""
    g = reg("hrr_xs2g.fuel_leu_bu0")
    d1, d2, a1, a2, f1, f2, s12 = g[:7]
    b2 = leakage()["B2"]
    r1 = a1 + s12 + d1 * b2 / s ** 2
    down = 1000 * s12 / r1
    th = down * a2 / (a2 + d2 * b2 / s)
    return [("leak fast", 1000 * d1 * b2 / s ** 2 / r1), ("absorbed above 0.625 eV", 1000 * a1 / r1),
            ("become thermal", down), ("leak thermal", down - th), ("absorbed thermal", th),
            ("new, from above 0.625 eV", 1000 * f1 / r1), ("new, from thermal fission", th * f2 / a2),
            ("new neutrons", 1000 * f1 / r1 + th * f2 / a2)]


def main():
    d, b, k4, lines, h, k5 = solve()
    r = Report()
    r.line("1. 1000 fission neutrons in the endless LEU lattice (Monte Carlo)")
    n = 1000.0
    rows = [("above 5.53 keV, all nuclei", b["fast"], b["new_fast"]),
            ("U-235, 0.625 eV - 5.53 keV", b["epi_u5"], b["new_epi"]),
            ("U-238, 0.625 eV - 5.53 keV", b["epi_u8"], 0.0),
            ("other nuclei, same range", b["epi_other"], 0.0),
            ("uranium, thermal", b["th_u"], b["new_th"]),
            ("other nuclei, thermal", b["th_other"], 0.0)]
    r.table(["place", "absorbed", "new neutrons"], [[x, n * a, n * c] for x, a, c in rows],
            ["s", ".1f", ".1f"])
    r.kv("sum absorbed (with n,2n)", n * sum(x[1] for x in rows), ".1f")
    r.kv("sum new = 1000 k_inf", n * sum(x[2] for x in rows), ".1f")
    r.kv("k_inf, one standard error", f"{b['k']:.5f}, {b['se']:.5f}")
    r.kv("active histories", b["hist"], "d")
    r.kv("become thermal", n * (b["th_u"] + b["th_other"]), ".1f")
    r.kv("U-235 / U-238 epithermal absorption", b["epi_u5"] / b["epi_u8"], ".2f")
    r.line()
    r.line("2. From the four factors to the Monte Carlo, per 1000 neutrons")
    r.table(["line", "new neutrons", "% of first"],
            [["four factors, 1000 k", k4, 100.0]] + [[x, v, 100 * v / k4] for x, v in lines]
            + [["sum", k4 + sum(v for _, v in lines), 100 * (1 + sum(v for _, v in lines) / k4)]],
            ["s", "+.1f", "+.2f"])
    r.kv("total change", 100 * sum(v for _, v in lines) / k4, "+.2f", "%")
    r.kv("four factors - ANL, relative", 100 * (d["k"] / anl_kinf("leu") - 1), "+.2f", "%")
    r.kv("four factors - Monte Carlo, relative", 100 * (d["k"] / b["k"] - 1), "+.2f", "%")
    r.line()
    r.line("3. U-235, epithermal, by hand from the printed cross sections")
    for lab, k, f in (("U-235 / U-238 absorption", "ratio", ".3f"), ("fission share", "fis", ".3f"),
                      ("alpha = capture / fission", "alpha", ".3f"), ("absorbed in U-238", "u8", ".1f"),
                      ("absorbed in U-235", "u5", ".1f"), ("new neutrons they give", "new", ".1f"),
                      ("new neutrons counted for them", "lost", ".1f"), ("difference", "net", "+.1f")):
        r.kv(lab, h[k], f)
    r.kv("difference, share of k_inf", 100 * h["rel"], "+.2f", "%")
    r.kv("k_inf with epithermal U-235 in the model", k5, ".4f")
    r.line()
    r.line("4. 1000 neutrons in the bare-equivalent core, two groups (EIR constants)")
    r.table(["step", "water 0.993", "water 0.900"],
            [[a[0], a[1], c[1]] for a, c in zip(core_count(), core_count(0.900 / 0.993))],
            ["s", ".1f", ".1f"])
    r.save("companion/ch09/expected/missing.txt")


if __name__ == "__main__":
    main()
