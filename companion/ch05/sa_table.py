"""Chapter 5 lesson: theoretical (carrier-free) specific and molar activity
of the campus products, from Appendix C half-lives and AME2020 masses
(eq-ch05-sa-max)."""
from __future__ import annotations

from common import data, model, mass_number
from homayoun.report import Report

NUCLIDES = ["F-18", "C-11", "Ga-68", "Cu-64", "Zr-89", "Lu-177", "I-131",
            "Mo-99", "Tc-99m"]


# [start: solve]
def solve():
    rows = []
    for n in NUCLIDES:
        t = data.half_life(n, "s")
        me = data.nuclear()["mass_excess"][n]["value"] / 1000.0   # MeV
        M = model.molar_mass(mass_number(n), me)
        a_g = model.max_specific_activity(t, M)                  # Bq/g
        a_mol = model.max_molar_activity(t)                      # Bq/mol
        rows.append((n, t, M, a_g / 1e9 / 1e3, a_mol / 1e9 / 1e6))
    return rows
# [end: solve]


def main():
    r = Report()
    r.line("Theoretical specific activity (no carrier): a = lambda N_A / M")
    r.line()
    r.table(["nuclide", "T1/2 s", "M g/mol", "GBq/mg", "GBq/umol"],
            [[n, t, M, a, am] for n, t, M, a, am in solve()],
            ["s", ".4g", ".3f", ".4g", ".4g"])
    r.save("companion/ch05/expected/sa_table.txt")


if __name__ == "__main__":
    main()
