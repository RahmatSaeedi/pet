"""Lesson 12-b: energy spectra of delayed neutrons (ENDF/B-VIII.0).

Mean energy and normalisation of the six U-235 delayed group spectra
(MF5/MT455, histograms) and of the abundance-weighted total, against the
prompt fission spectrum of Ch 6 (mean 2.00 MeV). Fraction of each spectrum
above 1 MeV. Writes diagrams/data/ch12-spectra.csv for the figure.
"""
from __future__ import annotations

import numpy as np

from common import data, endf8, model, spectra
from homayoun.report import Report, write_csv


def prompt():
    p = data.nuclear()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    return np.array(p["E_eV"], float), np.array(p["chi_per_eV"], float)


def frac_above_hist(E, chi, e0):
    de = np.diff(E)
    w = chi[:-1] * de
    lo = E[:-1]
    return float(w[lo >= e0].sum() / w.sum())


def mean_lin(E, chi):
    return float(np.trapezoid(E * chi, E) / np.trapezoid(chi, E))


def frac_above_lin(E, chi, e0):
    m = E >= e0
    return float(np.trapezoid(chi[m], E[m]) / np.trapezoid(chi, E))


# [start: solve]
def solve():
    k = endf8()
    a = k.b / k.beta
    sp = spectra()
    rows = []
    for i, (E, chi) in enumerate(sp):
        rows.append((i + 1, a[i], model.histogram_norm(E, chi),
                     model.histogram_mean(E, chi) / 1e3,
                     frac_above_hist(E, chi, 1.0e6)))
    mean_d = float(np.dot(a, [r[3] for r in rows]))
    above_d = float(np.dot(a, [r[4] for r in rows]))
    Ep, cp = prompt()
    mean_p = mean_lin(Ep, cp) / 1e3
    return rows, mean_d, above_d, mean_p, frac_above_lin(Ep, cp, 1e6)
# [end: solve]


def main():
    rows, md, ad, mp, ap = solve()
    r = Report()
    r.line("U-235 delayed-neutron spectra, ENDF/B-VIII.0 (MF5/MT455)")
    r.table(["group", "a_i", "norm", "mean keV", "frac > 1 MeV"], rows,
            ["d", ".4f", ".5f", ".1f", ".4f"])
    r.line()
    r.kv("delayed, abundance-weighted mean", md, ".1f", "keV")
    r.kv("delayed, fraction above 1 MeV", ad, ".4f")
    r.kv("prompt (Ch 6 PFNS) mean", mp, ".1f", "keV")
    r.kv("prompt, fraction above 1 MeV", ap, ".4f")
    r.kv("ratio prompt / delayed mean", mp / md, ".2f")
    r.save("companion/ch12/expected/l_spectra.txt")
    # figure data: spectra per unit lethargy E chi(E), 0.01 - 10 MeV
    k = endf8()
    a = k.b / k.beta
    grid = np.logspace(4, 7, 151)
    sp = spectra()
    Ep, cp = prompt()
    out = []
    for e in grid:
        d = 0.0
        for ai, (E, chi) in zip(a, sp):
            j = np.searchsorted(E, e, side="right") - 1
            d += ai * (chi[j] if 0 <= j < len(chi) - 1 else 0.0)
        out.append([e / 1e6, e * d, e * float(np.interp(e, Ep, cp))])
    write_csv("diagrams/data/ch12-spectra.csv", ["E", "delayed", "prompt"], out)


if __name__ == "__main__":
    main()
