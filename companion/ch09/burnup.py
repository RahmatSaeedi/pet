"""Chapter 9 lesson j: reactivity over the cycle. ANL EPRI-CELL k_inf of the
three fresh-to-50 % burnup cells (TECDOC-233 F-1 Table 8): the drop from
fresh to 5 % (xenon and samarium), the slope per % burnup, and the
comparison at equal mass of U-235 consumed and at equal energy. Plutonium
gives part of the energy, so the two are not the same: ANL's times to 50 %
burnup at equal power (1.165 and 1.467) against the mass ratios (1.143, 1.393)."""
from __future__ import annotations

import numpy as np

from common import FUELS, LABEL, reg, spec
from homayoun.report import Report


# [start: solve]
def solve():
    tab = np.array(reg("hrr_lattice.kinf_burnup"), float)
    bu = tab[:, 0]
    rows = []
    for j, fu in enumerate(FUELS):
        k = tab[:, j + 1]
        slope = np.polyfit(bu[1:], k[1:], 1)[0]           # per % after 5 %
        rows.append((fu, k[0], k[1], k[0] - k[1], slope * 10, k[-1]))
    m_heu = spec("heu")[1]
    time = dict(zip(FUELS, reg("hrr_lattice.time_to_50pct_burnup")))
    energy = []
    for j, fu in ((2, "meu"), (3, "leu")):
        ratio = spec(fu)[1] / m_heu
        b = 50.0 / time[fu]                        # energy of the HEU cell at 50 %
        energy.append((fu, ratio, time[fu], time[fu] / ratio, b, np.interp(b, bu, tab[:, j])))
    equal = []
    for b_heu in (10.0, 30.0, 50.0):
        k_h = np.interp(b_heu, bu, tab[:, 1])
        out = [b_heu, k_h]
        for j, fu in ((2, "meu"), (3, "leu")):
            b = b_heu * m_heu / spec(fu)[1]       # same U-235 fissioned
            out += [b, np.interp(b, bu, tab[:, j])]
        equal.append(out)
    return rows, equal, energy
# [end: solve]


def main():
    rows, equal, energy = solve()
    r = Report()
    r.table(["fuel", "k fresh", "k 5 %", "Xe+Sm drop", "dk/10 %", "k 50 %"],
            [[LABEL[f], a, b, c, d, e] for f, a, b, c, d, e in rows],
            ["s", ".5f", ".5f", ".5f", ".5f", ".5f"])
    r.line()
    r.line("Same mass of U-235 consumed as in HEU at the given %")
    r.table(["HEU %", "k HEU", "MEU %", "k MEU", "LEU %", "k LEU"],
            [list(x) for x in equal], [".0f", ".5f", ".2f", ".5f", ".2f", ".5f"])
    r.line()
    r.line("Equal energy, the HEU cell at 50 %: time ratio at equal power (ANL)")
    r.table(["fuel", "mass ratio", "time ratio", "energy per g U-235", "burnup %", "k_inf"],
            [[LABEL[f], a, t, e, b, k] for f, a, t, e, b, k in energy],
            ["s", ".3f", ".3f", ".3f", ".1f", ".4f"])
    r.save("companion/ch09/expected/burnup.txt")


if __name__ == "__main__":
    main()
