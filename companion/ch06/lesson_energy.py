"""Lesson b-energy: speed, relativistic check, de Broglie wavelength and
flight time of neutrons from 1 meV to 10 MeV (A-112 sample energies)."""
from __future__ import annotations

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def solve():
    rows = []
    for e in inp.reg("teach06.energies_eV"):
        v = m.speed(e)
        vr = m.speed_relativistic(e)
        lam = m.wavelength_nm(e)
        rows.append((e, v, (v - vr) / vr * 100.0, lam, 1.0 / v * 1e6))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Neutron speed v = c sqrt(2E/mc^2), relativistic error, de Broglie")
    r.line("wavelength h/p and time to fly 1 m")
    r.line()
    r.table(["E eV", "v m/s", "nonrel err %", "lambda nm", "t(1 m) us"],
            [list(x) for x in rows], [".4g", ".4g", ".2e", ".3e", ".4g"])
    r.line()
    r.kv("m_n c^2 (CODATA 2018)", m.MN_EV / 1e6, ".8f", "MeV")
    r.kv("kT at 293.6 K", m.kt(293.6), ".5f", "eV")
    r.kv("speed at 0.0253 eV", m.speed(m.E0), ".1f", "m/s")
    r.save("companion/ch06/expected/lesson_energy.txt")


if __name__ == "__main__":
    main()
