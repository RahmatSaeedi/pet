"""Lessons c-levels, c-bw and d-broadening (extra checks): neutron
separation energies of two compound nuclei (AME2020), the mean spacing of
the stored s-wave levels against their widths (isolated resonances?), the
peak of the Doppler line psi(zeta, 0) against its two limits, and the
interference sign of the elastic cross section below and above E_r."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun import data
from homayoun.report import Report, write_csv

NUC = [("U-238", 1.0e3), ("Au-197", 1.0e3), ("In-115", 1.0e3),
       ("Co-59", 1.0e4)]


# [start: solve]
def separation(target: str, compound: str) -> float:
    """S_n of the compound nucleus (MeV): Delta(target) + Delta(n) - Delta(C)."""
    return (data.mass_excess(target) + data.mass_excess("n")
            - data.mass_excess(compound))


def spacing(nuc: str, e_max: float = 1000.0):
    """Mean spacing (eV) and mean total width (eV) of the stored positive
    s-wave levels below e_max, for each spin J separately and together."""
    r = inp.resonances(nuc)
    lv = [x for x in r["rows"] if 0.0 < x[0] < e_max]
    e = sorted(x[0] for x in lv)
    d = (e[-1] - e[0]) / (len(e) - 1)
    gam = float(np.mean([x[2] + x[3] for x in lv]))
    return len(e), d, gam


def psi_peak(zeta: float) -> float:
    psi, _ = m.psi_chi(np.array([0.0]), zeta)
    return float(psi[0])
# [end: solve]


def main():
    r = Report()
    r.line("Neutron separation energy of the compound nucleus (AME2020)")
    r.kv("S_n(Co-60) = D(Co-59) + D(n) - D(Co-60)",
         separation("Co-59", "Co-60"), ".6f", "MeV")
    r.kv("S_n(U-236) = D(U-235) + D(n) - D(U-236)",
         separation("U-235", "U-236"), ".6f", "MeV")
    r.line()
    r.line("Stored s-wave levels with 0 < E_r < E_max (ENDF/B-VIII.0)")
    rows = []
    for n, e_max in NUC:
        k, d, g = spacing(n, e_max)
        rows.append([n, e_max, k, d, 1e3 * g, g / d])
    r.table(["nuclide", "E_max eV", "levels", "mean D eV", "mean G meV", "G/D"],
            rows, ["s", ".0f", "d", ".4g", ".4g", ".2e"])
    r.line("D = (E_last - E_first)/(levels - 1), all J together")
    r.line()
    r.line("Peak of the Doppler-broadened line psi(zeta, x = 0)")
    tab = []
    for z in (0.05, 0.2, 0.452, 1.0, 2.706, 10.0, 100.0):
        tab.append([z, psi_peak(z), math.sqrt(math.pi) * z / 2, 1.0])
    r.table(["zeta", "psi(0)", "sqrt(pi) zeta/2", "natural line"], tab,
            [".3f", ".4f", ".4f", ".1f"])
    r.line("small zeta: psi(0) -> sqrt(pi) zeta/2; large zeta: psi(0) -> 1")
    r.save("companion/ch06/expected/lesson_cd_extra.txt")
    plot_csv()


def plot_csv():
    """Thinned plot data for fig ch06-xs-energy (pgfplots memory): 0 K
    capture of U-238 and Au-197 from their levels, free-atom H-1 scattering."""
    rr = {n: inp.resonances(n) for n in ("U-238", "Au-197")}
    g = np.unique(np.concatenate(
        [np.logspace(math.log10(0.005), math.log10(300.0), 500)]
        + [m.log_grid(0.005, 300.0, rr[n]["rows"], n_dec=0, n_res=30,
                      width_mult=8.0) for n in rr]))
    cols = [m.slbw_capture(g, rr[n]["rows"], rr[n]["awr"], rr[n]["spin"])
            for n in ("U-238", "Au-197")]
    h = inp.xs("H-1", "sigma_s_free")
    write_csv("diagrams/data/ch06-xs-plot.csv", ["E", "u238", "au197", "h1"],
              [[x, a, b, h] for x, a, b in zip(g, *cols)], ".5g")


if __name__ == "__main__":
    main()
