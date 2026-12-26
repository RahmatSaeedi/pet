"""Lesson 12 / WE 33-6: lead-equivalent thickness of lead glass (narrow beam,
monoenergetic).  Lead's K edge (88 keV) makes the equivalence energy-dependent."""
import math

import common as C
from common import m


# [start: solve]
def equivalence():
    s = C.reg("lead_glass")
    glass = m.make_medium("lead_glass")
    lead = m.Medium("lead", {"Pb": 1.0}, 11.35, e_min=0.03)
    rows = []
    for E in s["energies_MeV"]:
        mg, ml = float(glass.mu(E)), float(lead.mu(E))
        t_eq = mg * s["glass_thickness_cm"] / ml
        rows.append((E, mg, ml, t_eq * 10.0, math.exp(-mg * s["glass_thickness_cm"])))
    return rows
# [end: solve]


def main():
    r = C.Report()
    r.line("Lead glass 1 cm (6.22 g/cm3, 75 wt % Pb) vs lead: narrow beam")
    r.table(["E MeV", "mu glass", "mu lead", "Pb-eq mm", "T glass"],
            [list(x) for x in equivalence()], [".3f", ".3f", ".3f", ".3f", ".2e"])
    r.save("companion/ch33/expected/l_glass.txt")


if __name__ == "__main__":
    main()
