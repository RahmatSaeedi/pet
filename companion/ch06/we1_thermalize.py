"""WE 6-1 (A): collisions to thermalize in H2O, D2O, Be and graphite;
moderating power and moderating ratio.

xi of a compound: Sigma_s-weighted average with free-atom (epithermal)
scattering cross sections; absorption at 2200 m/s (Sears 1992)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def media():
    """(name, density, molar mass, [(nuclide, atoms per molecule)])."""
    h2 = 2 * inp.isotope_mass("H-2") + inp.atomic_weight("O")
    h1 = 2 * inp.atomic_weight("H") + inp.atomic_weight("O")
    return [("H2O", inp.reg("materials06.water_density_20C"), h1,
             [("H-1", 2), ("O-16", 1)]),
            ("D2O", inp.reg("materials06.d2o_density_20C"), h2,
             [("H-2", 2), ("O-16", 1)]),
            ("Be", inp.density("Be"), inp.atomic_weight("Be"), [("Be-9", 1)]),
            ("graphite", inp.reg("hrr.graphite_density"),
             inp.atomic_weight("C"), [("C", 1)])]


def solve():
    e1 = inp.reg("slowing06.E_source_eV")
    e2 = inp.reg("slowing06.E_thermal_eV")
    out = []
    for name, rho, mm, comp in media():
        n_mol = m.number_density(rho, mm)
        parts, sig_a = [], 0.0
        for nuc, k in comp:
            ss = m.macro(k * n_mol, inp.xs(nuc, "sigma_s_free"))
            parts.append((m.xi(inp.awr_of(nuc)), ss))
            sig_a += m.macro(k * n_mol, inp.xs(nuc, "sigma_a"))
        xbar = m.xi_mixture(parts)
        sig_s = sum(s for _, s in parts)
        out.append(dict(name=name, rho=rho, xi=xbar, sig_s=sig_s, sig_a=sig_a,
                        power=xbar * sig_s, ratio=xbar * sig_s / sig_a,
                        n=m.collisions(e1, e2, xbar),
                        n1=m.collisions(e1, 1.0, xbar),
                        share1=parts[0][0] * parts[0][1] / (xbar * sig_s)))
    return e1, e2, out
# [end: solve]


def main():
    e1, e2, out = solve()
    r = Report()
    r.line(f"Slowing down from {e1:.3g} eV to {e2:g} eV (20 C; graphite 1.7 g/cm3)")
    r.line()
    r.table(["medium", "xi", "Sig_s 1/cm", "Sig_a 1/cm", "xi Sig_s", "ratio",
             "n(th)", "n(1 eV)"],
            [[x["name"], x["xi"], x["sig_s"], x["sig_a"], x["power"], x["ratio"],
              x["n"], x["n1"]] for x in out],
            ["s", ".4f", ".4g", ".3e", ".4g", ".4g", ".1f", ".1f"])
    r.line("xi Sig_s = moderating power (1/cm); ratio = xi Sig_s / Sig_a")
    r.line()
    r.kv("H2O: share of xi Sig_s from H", out[0]["share1"], ".4f")
    r.kv("D2O: share of xi Sig_s from D", out[1]["share1"], ".4f")
    r.kv("n(th) ratio graphite / H2O", out[3]["n"] / out[0]["n"], ".2f")
    r.save("companion/ch06/expected/we1_thermalize.txt")


if __name__ == "__main__":
    main()
