"""Chapter 9 lesson c: the reproduction factor eta of U-235 and of the HEU,
MEU and LEU meats, with three thermal data sets: 2200 m/s values, the
Westcott (Maxwellian, 293.6 K) values and the ANL thermal-group cross
sections of each cell (TECDOC-233 F-1 Tables 5-7)."""
from __future__ import annotations

from common import FUELS, LABEL, data, mass, meat_anl, model, nu235, xs, xs3g
from homayoun.report import Report


# [start: solve]
def solve():
    nu = nu235()
    sf5, sg5 = xs("U-235", "sigma_f"), xs("U-235", "sigma_g")
    gf, gg = xs("U-235", "g_f"), xs("U-235", "g_g")
    sa8 = xs("U-238", "sigma_g")
    sets = {"2200 m/s": (sf5, sf5 + sg5, sa8),
            "Westcott": (gf * sf5, gf * sf5 + gg * sg5, sa8)}
    eta5 = {k: nu * v[0] / v[1] for k, v in sets.items()}
    rows = []
    for fu in FUELS:
        m = meat_anl(fu)
        e = [model.eta_mix(nu, m["N5"], v[0], v[1], m["N8"], v[2])
             for v in sets.values()]
        g3 = xs3g(fu)[2]
        e.append(model.eta_mix(nu, m["N5"], g3[1], g3[0], m["N8"], g3[2]))
        share8 = m["N8"] * g3[2] / (m["N5"] * g3[0] + m["N8"] * g3[2])
        rows.append((fu, e, share8))
    return nu, eta5, rows
# [end: solve]


def main():
    nu, eta5, rows = solve()
    r = Report()
    r.kv("nu-bar of U-235 (thermal)", nu, ".4f")
    for k, v in eta5.items():
        r.kv(f"eta of pure U-235, {k}", v, ".4f")
    lam = data.nuclear()["diffusion_data"]["eta_thermal_20C"]["U-235"]["value"]
    r.kv("eta of U-235, Lamarsh table (20 C)", lam, ".3f")
    r.line()
    r.line("eta of the meat (U-235 + U-238) and the U-238 share of the")
    r.line("thermal absorption in uranium (ANL thermal group)")
    r.table(["fuel", "2200 m/s", "Westcott", "ANL group", "U-238 share"],
            [[LABEL[f], e[0], e[1], e[2], s] for f, e, s in rows],
            ["s", ".4f", ".4f", ".4f", ".4f"])
    r.save("companion/ch09/expected/eta.txt")


if __name__ == "__main__":
    main()
