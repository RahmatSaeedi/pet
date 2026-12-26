"""Lesson 8-d: Fermi age, thermal diffusion area, migration area and
resonance escape of the HRR-like mixture versus its water fraction.

Uranium fixed (one standard element per cell); aluminium fills the rest
(A-140, A-150). tau: age theory from the fission spectrum to 0.625 eV with
Al and U-238 as constant scatterers; L^2 = D_th / Sigma_a,th as in WE 8-6;
p: NR quadrature over the U-238 resonances below 1 keV at 293.6 K.
"""
from __future__ import annotations

import math

import numpy as np

import we2_resonance
from common import (MASS_RATIO, age_table, data, dilution_u238, mean_age, mixture, model, nxv,
                    thermal_constants, u238_resonances)
from homayoun.report import Report, write_csv
from we6_nonleakage import thermal_D


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    res, awr, R = u238_resonances()
    sp8 = 4 * math.pi * (R / 10) ** 2                      # barns
    E = np.logspace(math.log10(Ec), 3, 200000)
    cap, el, sp = model.slbw(E, res, awr, R, T)
    rows = []
    for fw in data.reg("slowing08.water_fraction_scan"):
        mix = mixture(fw)
        comp = [("H-1", mix["H-1"]), ("O-16", mix["O-16"])]
        s_al = mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free")
        extra = [(MASS_RATIO["Al-27"], s_al), (MASS_RATIO["U-238"], mix["U-238"] * model.BARN * sp8)]
        tau = mean_age(comp, Ec, table=age_table(comp, extra))
        L2 = thermal_D(mix) / thermal_constants(mix, T)["sig_a"]
        sd = dilution_u238(mix)
        I = model.ri_numeric(E, cap, el, sp, sd, "NR")
        xs = we2_resonance.xi_sigma_s(mix, sp8)
        p = model.escape_probability(mix["U-238"], I, xs)
        h_u = mix["H-1"] / mix["U-238"]
        rows.append((fw, h_u, tau, L2, tau + L2, sd, I, p))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("HRR-like mixture versus water fraction (uranium fixed); cm^2, b")
    r.line()
    r.table(["water", "H/U8", "tau", "L^2", "M^2", "sigma_d", "I_NR", "p_NR"],
            [list(x) for x in rows],
            [".2f", ".1f", ".1f", ".3f", ".1f", ".0f", ".2f", ".4f"])
    r.save("companion/ch08/expected/mixture_scan.txt")
    write_csv("diagrams/data/ch08-mixture.csv", ["fw", "tau", "l2", "m2", "p"],
              [[x[0], x[2], x[3], x[4], x[7]] for x in rows])


if __name__ == "__main__":
    main()
