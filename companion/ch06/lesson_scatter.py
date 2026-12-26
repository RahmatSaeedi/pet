"""Lesson e-distribution: isotropic CM scattering sampled by Monte Carlo
(A-112) for H-1, C and U-238: E'/E is uniform on [alpha, 1]; the mean
energy ratio, the mean lab cosine and the mean lethargy gain against the
formulas; lab angle against CM angle."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

NUC = ["H-1", "C", "U-238"]


# [start: solve]
def solve():
    n = int(inp.reg("teach06.lesson_mc_samples"))
    seed = int(inp.reg("teach06.lesson_mc_seed"))
    rows, samples = [], {}
    for nuc in NUC:
        a = inp.awr_of(nuc)
        s = m.scatter_mc(a, n, seed)
        samples[nuc] = s
        rows.append(dict(nuc=nuc, a=a, alpha=m.alpha(a),
                         min_mc=float(s["ratio"].min()),
                         mean_mc=s["mean_ratio"], mean_th=(1 + m.alpha(a)) / 2,
                         mu_mc=s["mean_mu_lab"], mu_th=m.mu_bar_lab(a),
                         du_mc=s["mean_du"], xi=m.xi(a)))
    return n, rows, samples
# [end: solve]


def main():
    n, rows, samples = solve()
    r = Report()
    r.line(f"Isotropic CM scattering, {n} samples per nuclide")
    r.line()
    r.table(["nuclide", "alpha", "min r", "<r>", "(1+a)/2",
             "<mu_L>", "2/(3A)", "<du>", "xi"],
            [[x["nuc"], x["alpha"], x["min_mc"], x["mean_mc"], x["mean_th"],
              x["mu_mc"], x["mu_th"], x["du_mc"], x["xi"]] for x in rows],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line("r = E'/E; A from AME2020 masses (H-1 0.9992, C-12 11.897, U-238 236.006)")
    r.line("<du> = mean of ln(E/E'), the lethargy gain per collision;")
    r.line(f"standard error of a sample mean = sd / {math.sqrt(n):.0f}")
    r.line()
    a_h, a_c = 1.0, inp.awr_of("C")
    r.line("Lab angle (degrees) for a CM angle theta_c (H: A = 1 exactly)")
    tab = []
    for th in (0, 45, 90, 135, 170):
        mu = math.cos(math.radians(th))
        tab.append([th, math.degrees(math.acos(float(m.lab_cosine(a_h, mu)))),
                    math.degrees(math.acos(float(m.lab_cosine(a_c, mu))))])
    r.table(["theta_c", "theta_L H-1", "theta_L C"], tab, [".0f", ".2f", ".2f"])
    r.save("companion/ch06/expected/lesson_scatter.txt")
    edges = np.linspace(0.0, 1.0, 51)
    mid = 0.5 * (edges[1:] + edges[:-1])
    hh, _ = np.histogram(samples["H-1"]["ratio"], bins=edges, density=True)
    hc, _ = np.histogram(samples["C"]["ratio"], bins=edges, density=True)
    write_csv("diagrams/data/ch06-energy-pdf.csv", ["r", "h", "c"],
              [[a, b, c] for a, b, c in zip(mid, hh, hc)], ".5g")


if __name__ == "__main__":
    main()
