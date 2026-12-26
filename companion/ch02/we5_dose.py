"""WE 2-5 (A): patient effective dose E = c_E A from published dose
coefficients (ICRP 128 where available; US labels otherwise), for labelled
planning activities (A-023) -- not an administration instruction.
"""
from __future__ import annotations

import model
from inputs import data
from homayoun.report import Report

TRACERS = [("[18F]FDG", "fdg_icrp128", "fdg", "ICRP 128"),
           ("[18F]DCFPyL", "f18_dcfpyl", "f18_dcfpyl", "US label"),
           ("[68Ga]PSMA-11", "ga68_psma11", "ga68_psma11", "US label"),
           ("[68Ga]DOTATATE", "ga68_dotatate", "ga68_dotatate", "US label"),
           ("[64Cu]DOTATATE", "cu64_dotatate", "cu64_dotatate", "US label"),
           ("[82Rb]Cl rest+stress", "rb82_icrp128", "rb82", "ICRP 128")]


# [start: solve]
def solve():
    plan = data.reg("dose_coeff.planning_MBq")
    rows = []
    for name, key, pk, basis in TRACERS:
        c = data.reg("dose_coeff." + key)
        a = plan[pk]
        rows.append((name, c, a, model.effective_dose(c, a), basis))
    a_fdg = plan["fdg"]
    basis = [(lbl, data.reg("dose_coeff." + k)) for lbl, k in
             [("ICRP 128 (ICRP 60 w_T)", "fdg_icrp128"),
              ("revised model, ICRP 103", "fdg_revised_icrp103"),
              ("voxel phantoms, ICRP 103", "fdg_andersson_icrp103")]]
    fdg_basis = [(lbl, c, model.effective_dose(c, a_fdg)) for lbl, c in basis]
    half = data.reg("pet_protocol.lafov_activity_factor")
    e_half = model.effective_dose(basis[0][1], half * a_fdg)
    return rows, fdg_basis, e_half
# [end: solve]


def main():
    rows, fdg_basis, e_half = solve()
    r = Report()
    r.table(["tracer", "c_E mSv/MBq", "A MBq", "E mSv", "coefficient"],
            [list(x) for x in rows], ["s", ".4f", ".0f", ".2f", "s"])
    r.line("A = planning activity (teaching), not an administration rule;")
    r.line("CT dose not included")
    r.line()
    r.line("[18F]FDG at 250 MBq on three dosimetric bases:")
    r.table(["basis", "c_E", "E mSv"], [list(x) for x in fdg_basis],
            ["s", ".4f", ".2f"])
    lo = min(x[2] for x in fdg_basis)
    hi = max(x[2] for x in fdg_basis)
    r.kv("spread of E across the bases", 100 * (hi - lo) / hi, ".1f", "%")
    r.kv("FDG E at half activity (LAFOV)", e_half, ".2f", "mSv")
    r.save("companion/ch02/expected/we5_dose.txt")


if __name__ == "__main__":
    main()
