"""WE 5-4 (A): specific activity versus injected mass for a receptor-targeted
agent (illustrative).

One Lu-177 therapy dose labels a fixed ligand amount (teaching values,
receptor.*). Compare no-carrier-added Lu-177 (all Lu atoms radioactive at
the reference time) with carrier-added Lu-177 (only a fraction of the Lu
atoms are Lu-177): number of Lu atoms, Lu mass, and the ratio of Lu atoms
to ligand molecules. Also the number of F-18 atoms in one FDG dose.
"""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    t_lu = data.half_life("Lu-177", "s")
    a = data.reg("receptor.therapy_activity_GBq") * 1e9
    n177 = model.atoms(a, t_lu)
    f_ca = data.reg("receptor.ca_lu177_atom_fraction")
    lig_mol = (data.reg("receptor.ligand_mass_ug") * 1e-6
               / data.reg("receptor.ligand_molar_mass"))
    lig = lig_mol * model.NA
    me = data.nuclear()["mass_excess"]["Lu-177"]["value"] / 1000.0
    m_lu = model.molar_mass(177, me) / model.NA      # g per Lu atom
    rows = []
    for name, n_lu in (("NCA", n177), ("CA", n177 / f_ca)):
        rows.append((name, n_lu, n_lu * m_lu * 1e6, n_lu / lig))
    n18 = model.atoms(data.reg("fdg.admin_activity_MBq") * 1e6,
                      data.half_life("F-18", "s"))
    return a, lig, rows, n18, n18 / model.NA * 1e12
# [end: solve]


def main():
    a, lig, rows, n18, pmol = solve()
    r = Report()
    r.kv("Lu-177 activity per dose", a / 1e9, ".1f", "GBq")
    r.kv("ligand molecules per dose", lig, ".3e")
    r.line()
    r.table(["Lu-177", "Lu atoms", "Lu mass ug", "Lu atoms/ligand"],
            [[n, x, mg, q] for n, x, mg, q in rows], ["s", ".3e", ".3f", ".3f"])
    r.line()
    r.kv("F-18 atoms in one FDG dose", n18, ".3e")
    r.kv("F-18 amount", pmol, ".2f", "pmol")
    r.save("companion/ch05/expected/we4_sa_mass.txt")


if __name__ == "__main__":
    main()
