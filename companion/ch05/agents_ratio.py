"""Chapter 5 lesson: metal atoms per ligand molecule for two imaging agents
and the therapy dose of WE 5-4 (no-carrier-added metal assumed for the
imaging agents; ligand amounts are teaching values)."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    lig_img = (data.reg("imaging_agents.imaging_ligand_mass_ug") * 1e-6
               / data.reg("receptor.ligand_molar_mass")) * model.NA
    lig_th = (data.reg("receptor.ligand_mass_ug") * 1e-6
              / data.reg("receptor.ligand_molar_mass")) * model.NA
    cases = [
        ("Ga-68 receptor imaging", "Ga-68",
         data.reg("imaging_agents.ga68_psma_activity_MBq") * 1e6, lig_img),
        ("Cu-64 receptor imaging", "Cu-64",
         data.reg("imaging_agents.cu64_dotatate_activity_MBq") * 1e6, lig_img),
        ("Lu-177 therapy (NCA)", "Lu-177",
         data.reg("receptor.therapy_activity_GBq") * 1e9, lig_th),
    ]
    rows = []
    for name, nuc, a, lig in cases:
        n = model.atoms(a, data.half_life(nuc, "s"))
        rows.append((name, a / 1e6, n, lig, n / lig))
    return rows
# [end: solve]


def main():
    r = Report()
    r.table(["agent", "MBq", "metal atoms", "ligands", "atoms/ligand"],
            [list(x) for x in solve()], ["s", ".0f", ".3e", ".3e", ".2e"])
    r.save("companion/ch05/expected/agents_ratio.txt")


if __name__ == "__main__":
    main()
