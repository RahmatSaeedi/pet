"""Chapter 9 lesson j: what conversion from HEU to LEU does to the neutron
flux at the same power. ANL core-average and flux-trap fluxes of the HEU
and LEU benchmark cores at BOL (TECDOC-233 F-1 Table 11), and a one-line
estimate: thermal flux per unit power ~ 1 / (U-235 thermal fission
macroscopic cross section x thermal share of fissions)."""
from __future__ import annotations

from common import FLUX_KEY, meat_anl, reg, spec, xs3g
from fission_split import solve as split
from homayoun.report import Report

COLS = ["core phi_1 (>5.53 keV)", "core phi_2 (epithermal)", "core phi_fast",
        "core phi_M (thermal group)", "trap average phi_M",
        "trap centre phi_M (axial)",
        "trap centre phi_M (midplane)"]


# [start: solve]
def solve():
    heu, leu = reg(FLUX_KEY["heu"]), reg(FLUX_KEY["leu"])
    ratios = [(c, l / h) for c, h, l in zip(COLS, heu, leu)]
    sh = {fu: s for fu, s, *_ in split()[2]}
    est = {}
    for fu in ("heu", "leu"):
        m = meat_anl(fu)
        sf = m["N5"] * xs3g(fu)[2][1]
        est[fu] = sh[fu][2] / sf                  # thermal fissions per phi_M
    m_h, m_l = spec("heu")[1], spec("leu")[1]
    return ratios, est["leu"] / est["heu"], m_l / m_h
# [end: solve]


def main():
    ratios, est, mass_ratio = solve()
    r = Report()
    r.line("LEU / HEU flux ratio at the same power (ANL, BOL)")
    r.table(["flux", "LEU/HEU"], [[c, x] for c, x in ratios], ["s", ".4f"])
    r.line()
    r.kv("U-235 per element, LEU / HEU", mass_ratio, ".4f")
    r.kv("estimate of core phi_M ratio", est, ".4f")
    r.save("companion/ch09/expected/conversion.txt")


if __name__ == "__main__":
    main()
