"""Lesson 3: the yield data of the chapter's products, by fissile nuclide and energy."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: table]
def table():
    rows = []
    for nuc in ("Mo-99", "I-131", "Cs-137", "Sr-90"):
        u = model.yield_cum(nuc, "U-235")
        p = model.yield_cum(nuc, "Pu-239")
        du = model.yield_unc(nuc, "U-235")
        rows.append((nuc, u, du / u * 100, p, p / u))
    return rows
# [end: table]


def energy_rows():
    out = []
    for nuc in ("Mo-99", "I-131", "Cs-137", "Sr-90"):
        e = [model.yield_energy(nuc, "U-235", k) for k in ("0.0253", "5e05", "1.4e07")]
        out.append((nuc, *e, (e[1] / e[0] - 1.0) * 100, (e[2] / e[0] - 1.0) * 100))
    return out


def jeff_rows():
    fy = data.nuclear()["fission_yields"]["U-235"]
    out = []
    for nuc in ("Mo-99", "I-131", "Cs-137"):
        a = fy[nuc]["cum"]
        b = fy[nuc]["jeff311_cum"]
        out.append((nuc, a, b, (b / a - 1) * 100))
    return out


def main():
    r = Report()
    r.line("Lesson 3: cumulative yields per fission (ENDF/B-VIII.0, thermal)")
    r.table(["nuclide", "U-235", "unc %", "Pu-239", "Pu/U"],
            [list(x) for x in table()], ["s", ".5f", ".2f", ".5f", ".3f"])
    r.line()
    r.line("U-235 cumulative yield versus incident neutron energy")
    r.table(["nuclide", "0.0253 eV", "0.5 MeV", "14 MeV", "d0.5 %", "d14 %"],
            [list(x) for x in energy_rows()],
            ["s", ".5f", ".5f", ".5f", "+.1f", "+.1f"])
    r.line("d = change in % on the thermal-yield base")
    r.line()
    r.line("ENDF/B-VIII.0 against JEFF-3.1.1 (cumulative, U-235)")
    r.table(["nuclide", "ENDF", "JEFF", "JEFF vs ENDF %"],
            [list(x) for x in jeff_rows()], ["s", ".5f", ".5f", "+.2f"])
    r.save("companion/ch27/expected/l_yields.txt")


if __name__ == "__main__":
    main()
