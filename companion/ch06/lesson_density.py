"""Lesson 6-b: number densities, macroscopic cross sections and mean free
paths of the HRR materials (water at the inlet temperature, aluminium,
graphite reflector, beryllium, cadmium)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def materials():
    """(name, density g/cm3, [(N per cm3, component nuclide or element)])."""
    w = inp.reg("materials06.water_density_38C")
    m_h2o = 2 * inp.atomic_weight("H") + inp.atomic_weight("O")
    n_w = m.number_density(w, m_h2o)
    rows = [("H2O 38 C", w, [(2 * n_w, "H-1"), (n_w, "O-16")])]
    for name, el, nuc, rho in [
            ("Al", "Al", "Al-27", inp.density("Al")),
            ("graphite", "C", "C", inp.reg("hrr.graphite_density")),
            ("Be", "Be", "Be-9", inp.density("Be")),
            ("Cd", "Cd", None, inp.density("Cd"))]:
        rows.append((name, rho, [(m.number_density(rho, inp.atomic_weight(el)),
                                  nuc or el)]))
    return rows


def sigmas(parts):
    """Sigma_a (2200 m/s, Sears), Sigma_s free atom (Atlas) and Sigma_s
    rigidly bound (Sears), all in 1/cm."""
    sa = ss = sb = 0.0
    for n, who in parts:
        if who in ("Cd",):
            e = inp.element("Cd")
            sa += m.macro(n, float(e["sigma_a"]))
            ss += m.macro(n, float(e["sigma_s_bound"]))
            sb += m.macro(n, float(e["sigma_s_bound"]))
            continue
        sa += m.macro(n, inp.xs(who, "sigma_a"))
        ss += m.macro(n, inp.xs(who, "sigma_s_free"))
        sb += m.macro(n, inp.xs(who, "sigma_s_bound"))
    return sa, ss, sb


def solve():
    out = []
    for name, rho, parts in materials():
        sa, ss, sb = sigmas(parts)
        out.append((name, rho, parts[0][0], sa, ss, sb, m.mean_free_path(sa),
                    m.mean_free_path(ss), m.mean_free_path(sb)))
    return out
# [end: solve]


def main():
    r = Report()
    r.line("Number densities and 2200 m/s macroscopic cross sections (1/cm);")
    r.line("Sig_s free: free-atom elastic (valid above ~1 eV); Sig_s bound:")
    r.line("rigidly bound atom (Sears 1992, low-energy limit); Cd: element")
    r.line()
    rows = solve()
    r.table(["material", "N 1/cm3", "Sig_a", "Sig_s,f", "Sig_s,b",
             "lam_a", "lam_s,f", "lam_s,b"],
            [[x[0]] + list(x[2:]) for x in rows],
            ["s", ".3e", ".4g", ".4g", ".4g", ".4g", ".3g", ".3g"])
    r.line("densities (g/cm3): " + ", ".join(f"{x[0].split()[0]} {x[1]:.4g}"
                                             for x in rows))
    r.line("Sig_s,f: free atom; Sig_s,b: bound atom")
    r.line("lam = 1/Sigma, mean free path in cm; N for H2O: H atoms (2 per molecule)")
    r.line()
    w = next(x for x in rows if x[0].startswith("H2O"))
    r.kv("H2O: Sig_s free / Sig_a", w[4] / w[3], ".1f")
    r.kv("H2O: Sig_s bound / Sig_a", w[5] / w[3], ".1f")
    r.save("companion/ch06/expected/lesson_density.txt")


if __name__ == "__main__":
    main()
