"""Lesson d-ejectile: energy of the neutron that leaves a cyclotron target,
from two-body kinematics (non-relativistic; product in its ground state).
The kinematic upper bound of the neutron energies the vault shielding of
Ch 34 must stop; the evaporation spectrum is softer.

Output: expected/ejectile.txt
"""
from __future__ import annotations

import common  # noqa: F401
from common import data, model, Report, R

REACTIONS = [R("O-18", "p", ["n"], "F-18"), R("Ni-64", "p", ["n"], "Cu-64"),
             R("Zn-68", "p", ["n"], "Ga-68"),
             # constituents of steel and of cobalt alloys in window foils
             R("Mn-55", "p", ["n"], "Fe-55"), R("Cr-53", "p", ["n"], "Mn-53"),
             R("Fe-57", "p", ["n"], "Co-57"), R("Co-59", "p", ["n"], "Ni-59")]
ANGLES = (0.0, 90.0, 180.0)


def table(t_a: float) -> list:
    rows = []
    for rx in REACTIONS:
        m = [model.mass_mev(x) for x in (rx.projectile, "n", rx.product)]
        rows.append([rx.label(), rx.q()]
                    + [model.ejectile_energy(t_a, rx.q(), *m, th)
                       for th in ANGLES])
    return rows


def main() -> None:
    e_beam = data.reg("cyclotron.energy")
    r = Report()
    r.line("Neutron kinetic energy (MeV) from (p,n), two-body kinematics,")
    r.line("product left in its ground state (upper bound of the spectrum)")
    for t_a in (e_beam, 12.0):
        r.line()
        r.line(f"proton energy {t_a:g} MeV")
        r.table(["reaction", "Q MeV", "0 deg", "90 deg", "180 deg"],
                table(t_a), ["s", "+.3f", ".2f", ".2f", ".2f"])
    m = [model.mass_mev(x) for x in ("H-1", "n", "F-18")]
    rx = REACTIONS[0]
    back = model.ejectile_energy(e_beam, rx.q(), *m, 180.0)
    r.line()
    r.kv("recoil of F-18 when the neutron goes straight back",
         e_beam + rx.q() - back, ".2f", "MeV")
    r.save("companion/ch03/expected/ejectile.txt")


if __name__ == "__main__":
    main()
