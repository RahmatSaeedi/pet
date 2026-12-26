"""Lesson 8-c: Fermi age as a function of the final energy.

Age-theory tau from the U-235 thermal fission spectrum (Ch 6) down to E
for four moderators, with ENDF/B-VIII.0 elastic cross sections, free atoms,
D = 1/(3 Sigma_tr), Sigma_tr = sum Sigma_s,j (1 - 2/(3 A_j)). Also the share
of the age gathered above 0.1 MeV, and the constant-cross-section estimate
ln(E0/E)/(3 Sigma_tr xi Sigma_s) with the 1 eV values and E0 = 2 MeV.
"""
from __future__ import annotations

import math

import numpy as np

from common import MASS_RATIO, age_table, data, mean_age, moderator, model, xs_func
from homayoun.report import Report, write_csv

MODS = ["H2O", "D2O", "Be", "graphite"]
# indium-115 first resonance (Ch 6 data): the classic age measurement energy
E_IN = float(data.nuclear()["neutron_xs"]["resonances"]["In-115"]["rows"][0][0])
E_PROBE = [1.0e5, 1.0e4, 1.0e3, 100.0, 10.0, E_IN, 0.625]


def constant_age(comp, E0, E1):
    s = [(N * model.BARN * float(xs_func(n)(1.0)), MASS_RATIO[n]) for n, N in comp]
    tr = sum(x * (1 - model.mu0_lab(A)) for x, A in s)
    xs = sum(x * model.xi(A) for x, A in s)
    return model.age_constant(0, tr, xs, E0, E1)


# [start: solve]
def solve():
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    out = {}
    for m in MODS:
        comp = moderator(m)["nuclides"]
        tab = age_table(comp)
        taus = [mean_age(comp, e, table=tab) for e in E_PROBE]
        frac_fast = (mean_age(comp, 1.0e5, table=tab)
                     / mean_age(comp, Ec, table=tab))
        out[m] = (taus, frac_fast, constant_age(comp, 2.0e6, Ec), tab)
    return Ec, out
# [end: solve]


def main():
    Ec, out = solve()
    r = Report()
    r.line("Age-theory tau (cm^2) from the fission spectrum down to E")
    r.line()
    r.table(["E (eV)"] + MODS,
            [[format(e, ".4g")] + [out[m][0][i] for m in MODS] for i, e in enumerate(E_PROBE)],
            ["s"] + [".1f"] * len(MODS))
    r.line()
    r.table(["moderator", "share above 0.1 MeV", "const-sigma tau"],
            [[m, out[m][1], out[m][2]] for m in MODS], ["s", ".3f", ".1f"])
    r.line(f"(const-sigma: 1 eV cross sections, 2 MeV -> {Ec:g} eV)")
    r.save("companion/ch08/expected/age_curves.txt")
    grid = np.logspace(math.log10(0.625), math.log10(1.0e6), 61)
    rows = []
    for e in grid:
        rows.append([e] + [mean_age(moderator(m)["nuclides"], e, table=out[m][3]) for m in MODS])
    write_csv("diagrams/data/ch08-age.csv", ["E", "h2o", "d2o", "be", "c"], rows)


if __name__ == "__main__":
    main()
