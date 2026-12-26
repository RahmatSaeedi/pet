"""Lesson 6-f: an illustrative three-part spectrum (Maxwellian + 1/E +
fission) for the four teaching positions of the HRR (A-100, A-102)."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


# [start: solve]
def chi_per_ev():
    e, c = inp.pfns()
    e, c = np.asarray(e, float), np.asarray(c, float)
    return lambda x: np.interp(x, e, c)


def spectrum(pos, e, t_k):
    return m.composite_spectrum(
        e, pos["phi_th"], pos["f"], t_k, inp.reg("spectra06.joining_kT"),
        inp.reg("spectra06.fission_join_eV"), chi_per_ev())


def grid():
    return np.logspace(-5, math.log10(2.0e7), 6001)


def band(e, phi, lo, hi):
    s = (e >= lo) & (e <= hi)
    return m.trapz(phi[s], e[s])


def solve():
    t = inp.reg("hrr.inlet_temperature") + 273.15
    e = grid()
    e_cd = inp.conv("E_cd_eV")
    out = []
    for p in inp.positions():
        s = spectrum(p, e, t)
        tot = m.trapz(s["total"], e)
        out.append(dict(name=p["name"], phi_th=p["phi_th"], f=p["f"],
                        phi_e=s["phi_e"], total=tot,
                        below=band(e, s["total"], e[0], e_cd) / tot,
                        epi=band(e, s["total"], e_cd, 1.0e5) / tot,
                        fast=band(e, s["total"], 1.0e5, e[-1]) / tot,
                        above1=band(e, s["total"], 1.0e6, e[-1]) / tot))
    return t, e, out
# [end: solve]


def main():
    t, e, out = solve()
    r = Report()
    r.line(f"Illustrative spectra at {t:.2f} K; joining at "
           f"{inp.reg('spectra06.joining_kT'):g} kT, fission above "
           f"{inp.reg('spectra06.fission_join_eV'):.0e} eV")
    r.line()
    r.table(["position", "phi_th", "f", "phi_epi", "phi tot", "<0.5eV",
             "epi", ">0.1M", ">1M"],
            [[x["name"].replace("graphite reflector", "graphite"), x["phi_th"],
              x["f"], x["phi_e"], x["total"], x["below"], x["epi"], x["fast"],
              x["above1"]] for x in out],
            ["s", ".2e", "g", ".2e", ".2e", ".3f", ".3f", ".3f", ".3f"])
    r.line("fluxes in n/(cm2 s); phi_epi per unit lethargy; shares of phi tot")
    r.save("companion/ch06/expected/lesson_spectrum.txt")
    p = inp.position("in-core")
    s = spectrum(p, e, t)
    sel = np.arange(0, e.size, 15)
    write_csv("diagrams/data/ch06-spectrum.csv", ["E", "total", "maxwell", "epi", "fis"],
              [[e[i], e[i] * s["total"][i] / p["phi_th"], e[i] * s["maxwell"][i] / p["phi_th"],
                e[i] * s["epi"][i] / p["phi_th"], e[i] * s["fission"][i] / p["phi_th"]]
               for i in sel], ".5g")


if __name__ == "__main__":
    main()
