"""Lesson b-flux: neutron density, flux and reaction-rate density in the
HRR flux trap (A-100 conventional thermal flux), a gold foil as the
absorber, and the flux per decade of energy in a 1/E region."""
from __future__ import annotations

import math

import inputs as inp
from inputs import model as m
from homayoun.report import Report


# [start: solve]
def solve():
    trap = inp.position("flux trap")
    phi = trap["phi_th"]                     # n v0, n/(cm2 s)
    v0_cm = m.V0 * 100.0
    n_neut = phi / v0_cm                     # neutrons per cm3
    rho = inp.reg("materials06.water_density_38C")
    n_w = m.number_density(rho, 2 * inp.atomic_weight("H") + inp.atomic_weight("O"))
    n_au = m.number_density(inp.density("Au"), inp.atomic_weight("Au"))
    sig_au = m.macro(n_au, inp.xs("Au-197", "sigma_g"))
    rate_density = sig_au * phi              # captures per cm3 per s
    per_atom = inp.xs("Au-197", "sigma_g") * m.BARN * phi
    phi_epi = phi / trap["f"]
    decade = phi_epi * math.log(10.0)
    return dict(phi=phi, n=n_neut, n_w=n_w, molecules_per_n=n_w / n_neut,
                n_au=n_au, sig_au=sig_au, rd=rate_density, per_atom=per_atom,
                phi_epi=phi_epi, decade=decade, f=trap["f"])
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("HRR flux trap (teaching value): neutron density and rates")
    r.kv("conventional thermal flux n v0", s["phi"], ".3e", "1/(cm2 s)")
    r.kv("neutron density n = phi / v0", s["n"], ".3e", "1/cm3")
    r.kv("water molecules per cm3 (38 C)", s["n_w"], ".3e", "1/cm3")
    r.kv("water molecules per neutron", s["molecules_per_n"], ".2e")
    r.line()
    r.kv("Au atoms per cm3 (metal)", s["n_au"], ".4e", "1/cm3")
    r.kv("Sigma_gamma of gold at 2200 m/s", s["sig_au"], ".4f", "1/cm")
    r.kv("capture rate density Sigma phi", s["rd"], ".3e", "1/(cm3 s)")
    r.kv("capture rate per Au atom sigma phi", s["per_atom"], ".3e", "1/s")
    r.line()
    r.kv("epithermal flux per lethargy phi/f", s["phi_epi"], ".3e", "1/(cm2 s)")
    r.kv("flux in one energy decade of 1/E", s["decade"], ".3e", "1/(cm2 s)")
    r.save("companion/ch06/expected/lesson_flux.txt")


if __name__ == "__main__":
    main()
