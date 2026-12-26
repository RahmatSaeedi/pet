"""WE 9-2 (A): thermal utilization of the HRR plate cell with and without the
disadvantage factor. Flat flux, one-group diffusion and slab collision
probabilities for HEU, MEU and LEU; an analog Monte Carlo check of the LEU
cell; and the effect of scaling every layer of the cell (fewer, thicker plates)."""
from __future__ import annotations

from common import FUELS, LABEL, cell_widths, meat_anl, model, reg, thermal_cp
from common import thermal_regions
from homayoun.report import Report
from thermal_cell import two_region


def f_flat_of(tr):
    w = tr["widths"]
    return model.f_flat(tr["sa_u"] * w[0], [(tr["sa"][0] - tr["sa_u"]) * w[0]]
                        + [tr["sa"][i] * w[i] for i in (1, 2, 3)])


# [start: solve]
def solve():
    rows = []
    for fu in FUELS:
        meat = meat_anl(fu)
        tr = thermal_regions(meat, fu)
        an = two_region(tr)
        cp = thermal_cp(meat, fu)
        zc = cp["avg"][2] / cp["avg"][0]
        rows.append((fu, f_flat_of(tr), an["zeta"], zc, cp["f"]))
    # Monte Carlo check of the LEU cell
    tr = thermal_regions(meat_anl("leu"))
    mean, sd = model.slab_mc_flux(tr["widths"], tr["st"], tr["ss"], tr["q"],
                                  200000, 9, 10)
    zeta_mc = mean[2] / mean[0]
    rel = ((sd[2] / mean[2]) ** 2 + (sd[0] / mean[0]) ** 2) ** 0.5
    zeta_sd = zeta_mc * rel
    # every layer k times thicker (fewer, thicker plates; same fractions)
    thick = []
    for k in (1, 2, 4):
        m = meat_anl("leu")
        w = [x * k for x in cell_widths()]
        cp = thermal_cp(m, "leu", 1.0, w)
        tr_k = thermal_regions(m, "leu", 1.0, w)
        zc = cp["avg"][2] / cp["avg"][0]
        thick.append((k, zc, f_flat_of(tr_k), cp["f"]))
    return rows, (zeta_mc, zeta_sd), thick
# [end: solve]


def main():
    rows, mc, thick = solve()
    r = Report()
    r.table(["fuel", "f flat", "zeta diff", "zeta CP", "f CP", "f CP/flat"],
            [[LABEL[f], ff, zd, zc, fc, fc / ff] for f, ff, zd, zc, fc in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("LEU zeta, Monte Carlo (200000 n)", mc[0], ".4f")
    r.kv("  standard deviation", mc[1], ".4f")
    r.line()
    r.line("LEU, every layer of the cell k times thicker")
    r.table(["k", "zeta CP", "f flat", "f CP"], [list(t) for t in thick],
            ["d", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Absorption products Sigma_a w with a uniform flux, and the mean flux of")
    r.line("everything outside the meat over the meat flux (CP)")
    out = []
    for fu in FUELS:
        tr, avg = thermal_regions(meat_anl(fu), fu), thermal_cp(meat_anl(fu), fu)["avg"]
        w = tr["widths"]
        u, o = tr["sa_u"] * w[0], [tr["sa"][i] * w[i] for i in (1, 2, 3)]
        zeta = sum(x * avg[i + 1] for i, x in enumerate(o)) / sum(o) / avg[0]
        zd = two_region(tr)["zeta"]
        al = tr["sa"][0] * w[0] - u
        out.append([LABEL[fu], tr["const"]["sa5"], tr["sa_u"], u, al, sum(o), zeta, u / (u + al + zd * sum(o))])
    r.table(["fuel", "sig_a5", "Sa uran.", "uranium", "Al meat", "outside", "zeta", "f diff."], out,
            ["s", ".1f", ".4f", ".5f", ".5f", ".5f", ".4f", ".4f"])
    r.save("companion/ch09/expected/we2_futil.txt")


if __name__ == "__main__":
    main()
