"""Lesson c-gamma: excited states, gamma emission and isomers. The main
gamma lines of campus nuclides (ENSDF) with the recoil energy of the
emitting nucleus, and the three isomers met in this book.

Output: expected/gammas.txt
"""
from __future__ import annotations

import common  # noqa: F401
from common import data, model, Report

# nuclide whose decay gives the line, and the nucleus that emits the photon
LINES = [("Tc-99m", "Tc-99"), ("I-131", "Xe-131"), ("Zr-89", "Y-89"),
         ("I-124", "Te-124"), ("Cu-64", "Ni-64"), ("Lu-177", "Hf-177"),
         ("Mo-99", "Tc-99")]
ISOMERS = ["Tc-99m", "Te-131m", "Lu-177m"]


def main() -> None:
    r = Report()
    r.line("Strongest gamma line of each decay (ENSDF) and recoil energy")
    rows = []
    for nuc, emitter in LINES:
        g = max(data.nuc(nuc)["gammas"], key=lambda x: x["I_pct"])
        e = g["E_keV"] / 1000.0
        m_c2 = model.mass_mev(emitter)
        rows.append([nuc, emitter, g["E_keV"], g["I_pct"],
                     model.gamma_recoil(e, m_c2) * 1e6])
    r.table(["decay", "emitter", "E_g keV", "I %", "recoil eV"], rows,
            ["s", "s", ".2f", ".3g", ".3f"])
    r.line()
    r.line("Isomers (ENSDF): level energy, half-life and decay modes")
    rows = []
    for iso in ISOMERS:
        n = data.nuc(iso)
        hl = n["half_life"]
        modes = ", ".join(f"{d['mode']} {d['br']:g}" for d in n["decay"])
        rows.append([iso, float(n["excitation_keV"]),
                     f"{hl['value']:g} {hl['unit']}", modes])
    r.table(["isomer", "E keV", "T1/2", "modes %"], rows,
            ["s", ".2f", "s", "s"])
    r.save("companion/ch03/expected/gammas.txt")


if __name__ == "__main__":
    main()
