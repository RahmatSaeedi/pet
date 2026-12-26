"""Lesson b-receptor: ligand mass, equilibrium receptor occupancy and the
mass limit it implies (eq-ch05-occupancy, eq-ch05-mass-limit, eq-ch05-am-min).

Illustrative only (A-099): one compartment of volume V, free ligand = total
ligand, equilibrium binding with dissociation constant K_D. Imaging example:
[68Ga]Ga-PSMA-11 activity (A-095) with the teaching ligand mass and molar
mass (A-087, A-095).
"""
from __future__ import annotations

from common import data, model
from homayoun.report import Report, write_csv

MASSES_UG = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]


# [start: solve]
def solve():
    kd = data.reg("receptor.kd_nM") * 1e-9               # mol/L
    vol = data.reg("receptor.distribution_volume_L")      # L
    occ_max = data.reg("receptor.occupancy_max")
    mm = data.reg("receptor.ligand_molar_mass")           # g/mol
    rows = []
    for m in MASSES_UG:
        mol = m * 1e-6 / mm
        c = mol / vol
        rows.append((m, mol * model.NA, c * 1e9, model.occupancy(c, kd)))
    m_lim = model.mass_limit_ug(kd, vol, occ_max, mm)
    act = data.reg("imaging_agents.ga68_psma_activity_MBq") * 1e6   # Bq
    am_min = act / (m_lim * 1e-6 / mm) / 1e15            # GBq per umol
    m_img = data.reg("imaging_agents.imaging_ligand_mass_ug")
    am_img = act / (m_img * 1e-6 / mm) / 1e15
    am_max = model.max_molar_activity(data.half_life("Ga-68", "s")) / 1e15
    return kd, vol, occ_max, rows, m_lim, am_min, m_img, am_img, am_max
# [end: solve]


def main():
    kd, vol, occ, rows, m_lim, am_min, m_img, am_img, am_max = solve()
    r = Report()
    r.line(f"K_D {kd * 1e9:g} nM, volume {vol:g} L, ligand 1000 g/mol "
           "(illustrative)")
    r.line()
    r.table(["mass ug", "molecules", "conc. nM", "occupancy"],
            [list(x) for x in rows], ["g", ".3e", ".4f", ".4f"])
    r.line()
    r.kv(f"mass limit for occupancy {occ:g}", m_lim, ".3f", "ug")
    r.kv("imaging ligand mass (illustrative)", m_img, "g", "ug")
    r.kv("apparent molar activity, 20 ug", am_img, ".2f", "GBq/umol")
    r.kv("molar activity needed at the limit", am_min, ".1f", "GBq/umol")
    r.kv("theoretical Ga-68 molar activity", am_max, ".4g", "GBq/umol")
    r.save("companion/ch05/expected/occupancy.txt")
    pts = []
    m = 0.05
    mm = data.reg("receptor.ligand_molar_mass")
    while m <= 200.0:
        c = m * 1e-6 / mm / vol
        pts.append([m, model.occupancy(c, kd)])
        m *= 1.12
    write_csv("diagrams/data/ch05-occupancy.csv", ["ug", "occ"], pts)


if __name__ == "__main__":
    main()
