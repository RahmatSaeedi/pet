"""Lesson 12-i (source), box: which nuclei near a core give photoneutrons.

Threshold of the (gamma, n) reaction from AME2020 mass excesses: the neutron
separation energy S_n = m(residue) + m(n) - m(target), plus the recoil of the
residue, E_th = S_n (1 + S_n / (2 M c^2)). Natural abundance of the target
nuclide beside it.
"""
from __future__ import annotations

from common import data
from homayoun.report import Report

PAIRS = (("Be-9", "Be-8"), ("H-2", "H-1"), ("C-13", "C-12"), ("C-12", "C-11"))


# [start: solve]
def solve():
    u = data.constant("u_c2_MeV")
    rows = []
    for target, residue in PAIRS:
        sn = data.mass_excess(residue) + data.mass_excess("n") - data.mass_excess(target)
        M = float(target.split("-")[1]) * u + data.mass_excess(target)
        rows.append((target, sn, sn * (1.0 + sn / (2.0 * M))))
    return rows
# [end: solve]


def main():
    r = Report()
    r.line("Photoneutron thresholds from AME2020 masses")
    r.table(["nuclide", "S_n MeV", "threshold MeV"], solve(), ["s", ".4f", ".4f"])
    r.save("companion/ch12/expected/l_photoneutron.txt")


if __name__ == "__main__":
    main()
