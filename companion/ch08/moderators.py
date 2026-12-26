"""Lesson 8-b: slowing-down power, moderating ratio and time scales.

For H2O, D2O, Be and graphite at the Lamarsh Table 5.2 densities:
xi Sigma_s at 1 eV (ENDF/B-VIII.0), the moderating ratio with the thermal
absorption of Lamarsh Table 5.2 and with Ch 6 2200 m/s data, the time to
slow down from 2 MeV to 1 eV (energy-dependent cross sections) and the
thermal diffusion time 1/(v0 Sigma_a,2200).
"""
from __future__ import annotations

import math

import numpy as np

from common import (MASS_RATIO, THERMAL_KEY, bounds, data, lamarsh, maxwell_factor,
                    moderator, model, nxv, xs_func, xs_table)
from homayoun.report import Report, write_csv

MODS = ["H2O", "D2O", "Be", "graphite"]


def xi_sigma_s(comp, E):
    return sum(model.xi(MASS_RATIO[n]) * N * model.BARN * float(xs_func(n)(E))
               for n, N in comp)


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    v0 = model.speed(0.0253)
    rows = []
    for m in MODS:
        comp = moderator(m)["nuclides"]
        xs1 = xi_sigma_s(comp, 1.0)
        sa_lam = float(lamarsh("moderators_20C", m)["sigma_a_cm"])
        sa_2200 = sum(N * model.BARN * nxv(THERMAL_KEY[n], "sigma_g")
                      for n, N in comp)
        sa_max = sa_2200 * maxwell_factor(T)
        # time from 2 MeV to 1 eV: dt = du / (xi Sigma_s(E) v(E))
        u = np.linspace(0.0, math.log(2e6), 4001)
        E = 2e6 * np.exp(-u)
        y = [1.0 / (xi_sigma_s(comp, e) * model.speed(e)) for e in E]
        t_sd = float(np.trapezoid(y, u))
        t_d = 1.0 / (v0 * sa_lam / maxwell_factor(T))
        rows.append((m, xs1, sa_lam, xs1 / sa_lam, sa_max, xs1 / sa_max,
                     t_sd, t_d))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Slowing-down power xi*Sigma_s (1 eV, 1/cm), thermal Sigma_a (1/cm),")
    r.line("moderating ratio MR; L = Lamarsh Table 5.2, C6 = Ch 6 data, 293.6 K")
    r.line()
    r.table(["moderator", "xiSs", "Sa(L)", "MR(L)", "Sa(C6)", "MR(C6)"],
            [[m, a, b, c, d, e] for m, a, b, c, d, e, _, _ in rows],
            ["s", ".4g", ".3e", ".0f", ".3e", ".0f"])
    r.line()
    r.line("Time scales (microseconds)")
    r.table(["moderator", "t 2MeV>1eV", "t_diff thermal"],
            [[m, t1 * 1e6, t2 * 1e6] for m, *_, t1, t2 in rows],
            ["s", ".3g", ".4g"])
    r.kv("HRR prompt generation time (LEU)", data.reg("hrr.generation_time"), ".2f", "us")
    r.save("companion/ch08/expected/moderators.txt")
    b = bounds()
    mid = np.sqrt(b[:-1] * b[1:])
    nucs = ["H-1", "H-2", "Be-9", "C-12", "O-16"]
    tab = {n: xs_table(n) for n in nucs}
    write_csv("diagrams/data/ch08-sigma.csv", ["E"] + ["h1", "h2", "be", "c", "o"],
              [[mid[i]] + [tab[n][i] for n in nucs] for i in range(len(mid))])


if __name__ == "__main__":
    main()
