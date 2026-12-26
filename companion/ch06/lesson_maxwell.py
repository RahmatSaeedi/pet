"""Lesson 6-f: properties of the thermal Maxwellian at moderator
temperatures of the HRR pool (20 C to 60 C)."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


# [start: solve]
def solve():
    t0 = inp.conv("T0_K")
    rows = []
    for tc in inp.reg("spectra06.T_moderator_C"):
        t = tc + 273.15
        k = m.kt(t)
        rows.append((tc, t, 1e3 * k, 1.5e3 * k, 2e3 * k, m.v_most_probable(t),
                     m.v_mean(t), math.sqrt(math.pi) / 2 * math.sqrt(t0 / t)))
    return t0, m.kt(t0), m.speed(m.kt(t0)), rows
# [end: solve]


def main():
    t0, k0, v0, rows = solve()
    r = Report()
    r.kv("T0 (kT0 = 0.0253 eV)", t0, ".1f", "K")
    r.kv("kT0 from CODATA k_B", 1e3 * k0, ".4f", "meV")
    r.kv("speed at kT0", v0, ".1f", "m/s")
    r.line()
    r.table(["T C", "T K", "kT meV", "<E>n meV", "<E>phi meV", "v_T m/s",
             "v_mean m/s", "1/v factor"],
            [list(x) for x in rows],
            [".0f", ".2f", ".3f", ".3f", ".3f", ".0f", ".0f", ".4f"])
    r.line("<E>n: mean energy of the neutron density (3kT/2); <E>phi: of the")
    r.line("flux (2kT); 1/v factor = (sqrt(pi)/2) sqrt(T0/T) = sigma_avg/sigma0")
    r.line()
    r.line("Numerical checks at 38 C (trapezoid rule on a log grid)")
    t = 38 + 273.15
    e = np.logspace(-6, 1, 200001)
    nd, fl = m.maxwell_energy_pdf(e, t), m.maxwell_flux_pdf(e, t)
    s1v = np.sqrt(m.E0 / e)                       # sigma/sigma0 of a 1/v absorber
    r.kv("integral of n(E) dE", m.trapz(nd, e), ".6f")
    r.kv("mean energy of n(E) / kT", m.trapz(e * nd, e) / m.kt(t), ".5f")
    r.kv("mean energy of phi(E) / kT", m.trapz(e * fl, e) / m.kt(t), ".5f")
    r.kv("<sigma>_phi / sigma0 (numeric, 1/v)", m.trapz(s1v * fl, e), ".5f")
    r.kv("(sqrt(pi)/2) sqrt(T0/T)", math.sqrt(math.pi) / 2 * math.sqrt(t0 / t), ".5f")
    r.kv("v_mean / v0 at 38 C", m.v_mean(t) / m.V0, ".5f")
    r.kv("share of n(E) above 5 kT", m.trapz(nd[e > 5 * m.kt(t)], e[e > 5 * m.kt(t)]), ".2e")
    r.kv("share of n(E) above 0.5 eV", m.trapz(nd[e > 0.5], e[e > 0.5]), ".2e")
    r.save("companion/ch06/expected/lesson_maxwell.txt")
    # speed curves at 20 C for the figure: share of neutrons and share of the
    # flux per km/s (both areas are 1)
    v = np.linspace(0.0, 7000.0, 281)
    nv = m.maxwell_speed_pdf(v, 293.15)
    fv = v * nv / m.v_mean(293.15)
    write_csv("diagrams/data/ch06-maxwell.csv", ["v", "n", "phi"],
              [[a / 1e3, 1e3 * b, 1e3 * c] for a, b, c in zip(v, nv, fv)], ".5g")


if __name__ == "__main__":
    main()
