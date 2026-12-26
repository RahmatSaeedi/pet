"""Chapter 9 lesson g: where the fissions of the HRR fuel happen, by energy
group, from the ANL three-group microscopic cross sections of the fresh
cells (TECDOC-233 F-1 Tables 5-7) and the ANL core-average fluxes at BOL
(Table 11). The fast-fission factor follows (A-170)."""
from __future__ import annotations

from common import FLUX_KEY, FUELS, LABEL, epsilon_estimate, meat_anl, nu235
from common import nu238_fast, reg, xs3g
from homayoun.report import Report


# [start: solve]
def solve():
    rows = []
    for fu in FUELS:
        m = meat_anl(fu)
        fl = reg(FLUX_KEY[fu])
        phi = [fl[0], fl[1], fl[3]]           # >5.53 keV, epithermal, thermal
        g = xs3g(fu)
        f5 = [m["N5"] * g[i][1] * phi[i] for i in range(3)]
        f8 = [m["N8"] * g[i][3] * phi[i] for i in range(3)]
        tot = sum(f5) + sum(f8)
        a8 = [m["N8"] * g[i][2] * phi[i] for i in range(3)]
        a5 = [m["N5"] * g[i][0] * phi[i] for i in range(3)]
        rows.append((fu, [x / tot for x in f5], sum(f8) / tot,
                     a8[1] / (sum(a5) + sum(a8)), phi[0] / phi[2],
                     epsilon_estimate(fu, m, FLUX_KEY[fu])))
    return nu235(), nu238_fast(), rows
# [end: solve]


def main():
    nu5, nu8, rows = solve()
    r = Report()
    r.kv("nu-bar U-235 thermal", nu5, ".4f")
    r.kv("nu-bar U-238 at 2 MeV (ENDF/B-VIII.0)", nu8, ".4f")
    r.line()
    r.line("Share of all fissions (core-average BOL fluxes)")
    r.table(["fuel", "U5 fast", "U5 epi", "U5 th", "U8", "phi1/phiM"],
            [[LABEL[f], s[0], s[1], s[2], s8, ph] for f, s, s8, a, ph, e in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".3f"])
    r.line()
    r.table(["fuel", "U-238 epi capture share", "epsilon"],
            [[LABEL[f], a, e] for f, s, s8, a, ph, e in rows], ["s", ".4f", ".5f"])
    r.save("companion/ch09/expected/fission_split.txt")


if __name__ == "__main__":
    main()
