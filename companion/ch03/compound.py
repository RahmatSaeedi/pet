"""Lessons of section f (reaction mechanisms): excitation energy of the
compound nucleus formed by the cyclotron beam on the PET targets, and the
exit channels of p + Ni-64 that are open at three beam energies.

Outputs: expected/compound.txt, diagrams/data/ch03-ladder.csv,
ch03-ladder-beam.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, R, write_csv

TARGETS = ["O-18", "Ni-64", "Zn-68", "Y-89"]
NI_CHANNELS = [R("Ni-64", "p", ["g"], "Cu-65"),
               R("Ni-64", "p", ["n"], "Cu-64"),
               R("Ni-64", "p", ["a"], "Co-61"),
               R("Ni-64", "p", ["n", "p"], "Ni-63"),
               R("Ni-64", "p", ["n", "n"], "Cu-63"),
               R("Ni-64", "p", ["n", "a"], "Co-60"),
               R("Ni-64", "p", ["n", "n", "n"], "Cu-62")]


# [start: solve]
def compound_state(target: str, t_lab: float) -> tuple[str, float, float]:
    """Compound nucleus, proton separation energy S_p, and E* (MeV)."""
    z, a = model.za(target)
    c = model.name_of(z + 1, a + 1)
    return c, model.separation_energy("p", target), \
        model.excitation_energy("p", target, t_lab)
# [end: solve]


def main() -> None:
    e_beam = data.reg("cyclotron.energy")
    r = Report()
    r.line("Compound nucleus formed by protons on the PET targets")
    r.line()
    rows = []
    for t in TARGETS:
        for e in (10.0, e_beam):
            c, sp, ex = compound_state(t, e)
            rows.append([f"p + {t}", c, e, sp, ex])
    r.table(["entrance", "compound", "E_lab", "S_p MeV", "E* MeV"], rows,
            ["s", "s", ".0f", ".3f", ".3f"])
    r.line()
    r.line("Exit channels of p + Ni-64 (Q, exact threshold; o = open)")
    energies = (6.0, 12.0, e_beam)
    rows = []
    for rx in NI_CHANNELS:
        th = model.reaction_threshold(rx)
        rows.append([rx.label(), rx.q(), th]
                    + ["o" if e > th else "-" for e in energies])
    r.table(["channel", "Q MeV", "T_th MeV"]
            + [f"{e:g} MeV" for e in energies], rows,
            ["s", "+.3f", ".3f", "s", "s", "s"])
    r.line()
    sp = model.separation_energy("p", "Ni-64")
    r.line("Energy of each exit channel above the Cu-65 ground state")
    r.line("(= S_p - Q), and E* reached by the beam (energy ladder)")
    lad = [[rx.label(), sp - rx.q()] for rx in NI_CHANNELS[1:6]]
    r.table(["channel", "level MeV"], lad, ["s", ".3f"])
    beam = [[e, model.excitation_energy("p", "Ni-64", e)]
            for e in energies]
    for e, ex in beam:
        r.kv(f"E* of Cu-65 at {e:g} MeV", ex, ".3f", "MeV")
    write_csv("diagrams/data/ch03-ladder.csv", ["k", "E"],
              [[1, 0.0], [2, sp]] + [[i + 3, x[1]] for i, x in
                                     enumerate(lad)])
    write_csv("diagrams/data/ch03-ladder-beam.csv", ["Ep", "Ex"], beam)
    r.line()
    r0 = data.reg("nuclear_models.r0_charge_fm")
    for e in (10.0, e_beam):
        m_p = model.mass_mev("p")
        beta = (2.0 * e / m_p) ** 0.5
        diam = 2.0 * r0 * 64 ** (1 / 3)                  # fm, Ni-64
        t = diam / (beta * 2.99792458e23)                # c in fm/s
        r.kv(f"transit time of a {e:g} MeV p across Ni-64", t, ".2e", "s")
    r.save("companion/ch03/expected/compound.txt")


if __name__ == "__main__":
    main()
