"""WE 6-9 (N): the U-235 thermal prompt fission neutron spectrum of
ENDF/B-VIII.0 against Maxwellian and Watt fits; fractions above energies;
fission-spectrum-averaged cross sections of two threshold reactions
(TENDL-2019 shapes from Chapter 3, teaching data, D-030)."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import least_squares

import inputs as inp
from inputs import model as m
from homayoun import data
from homayoun.report import Report, write_csv

CUTS = [0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
REACTIONS = ["Zn-64(n,p)Cu-64", "Ni-58(n,p)Co-58"]


# [start: solve]
def tabulated():
    e, c = inp.pfns()
    # energies in MeV, spectrum per MeV
    return np.asarray(e, float) / 1e6, np.asarray(c, float) * 1e6


def fits(e, c):
    mean = m.tab_mean(e, c)
    t_max = 2.0 * mean / 3.0          # Maxwellian with the same mean
    sel = (e > 0.05) & (e < 12.0)
    w = np.sqrt(c[sel] * (e[sel][1] - e[sel][0] + np.gradient(e[sel])))

    def res(p):
        return (m.watt(e[sel], p[0], p[1]) - c[sel]) * w / c[sel].max()
    a, b = least_squares(res, [1.0, 2.0], bounds=([0.3, 0.1], [3.0, 10.0])).x
    return mean, t_max, a, b


def spectrum_average(e, c, reaction):
    xs = data.nuclear()["cross_sections"][reaction]
    ex, sx = np.asarray(xs["E_MeV"], float), np.asarray(xs["xs_mb"], float)
    grid = e[(e >= ex[0]) & (e <= ex[-1])]
    s = np.interp(grid, ex, sx)
    ch = np.interp(grid, e, c)
    avg = m.trapz(s * ch, grid) / m.trapz(c, e)     # whole spectrum
    smax = sx.max()
    i = int(np.nonzero(sx >= 0.1 * smax)[0][0])     # as Chapter 3:
    e10 = float(ex[i - 1] + (0.1 * smax - sx[i - 1])  # interpolated
                * (ex[i] - ex[i - 1]) / (sx[i] - sx[i - 1]))
    frac = m.tab_fraction_above(e, c, e10)
    return avg, e10, frac, avg / frac


def solve():
    e, c = tabulated()
    mean, t_max, a, b = fits(e, c)
    peak = float(e[np.argmax(c)])
    rows = []
    for x in CUTS:
        y = x / t_max
        fm = (math.erfc(math.sqrt(y))
              + 2 * math.sqrt(y / math.pi) * math.exp(-y))
        g = np.linspace(x, 40, 40001)
        fw = m.trapz(m.watt(g, a, b), g)
        rows.append((x, m.tab_fraction_above(e, c, x), fm, fw))
    reac = [(r,) + spectrum_average(e, c, r) for r in REACTIONS]
    return e, c, mean, m.tab_median(e, c), peak, t_max, a, b, rows, reac
# [end: solve]


def main():
    e, c, mean, med, peak, t_max, a, b, rows, reac = solve()
    r = Report()
    r.kv("ENDF/B-VIII.0 mean energy", mean, ".4f", "MeV")
    r.kv("published mean (Brown 2018)",
         float(inp.u235()["pfns_thermal"]["mean_MeV_published"]["value"]), ".2f", "MeV")
    r.kv("median energy", med, ".4f", "MeV")
    r.kv("most probable tabulated point", peak, ".4f", "MeV")
    r.kv("Maxwellian T with the same mean", t_max, ".4f", "MeV")
    r.kv("Watt fit a", a, ".4f", "MeV")
    r.kv("Watt fit b", b, ".4f", "1/MeV")
    r.kv("Watt mean 3a/2 + a^2 b/4", m.watt_mean(a, b), ".4f", "MeV")
    r.line()
    r.table(["E > MeV", "ENDF/B-VIII.0", "Maxwellian", "Watt fit"],
            [list(x) for x in rows], [".1f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Fission-spectrum-averaged cross sections (TENDL-2019 shapes, mb)")
    r.table(["reaction", "avg mb", "E10 MeV", "frac > E10", "avg/frac mb"],
            [list(x) for x in reac], ["s", ".4g", ".2f", ".4f", ".4g"])
    r.line("E10: sigma reaches 10 % of its peak (interpolated, as Chapter 3)")
    r.save("companion/ch06/expected/we9_pfns.txt")
    g = np.logspace(-2, math.log10(20), 300)
    write_csv("diagrams/data/ch06-pfns.csv", ["E", "endf", "maxw", "watt"],
              [[x, float(np.interp(x, e, c)), float(m.maxwell_fission(x, t_max)),
                float(m.watt(x, a, b))] for x in g], ".5g")


if __name__ == "__main__":
    main()
