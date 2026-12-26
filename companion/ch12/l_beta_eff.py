"""Lesson 12-c: why beta_eff differs from beta - the age of a neutron.

Fermi age from the birth energy down to 0.625 eV in the homogenised
HRR-like LEU cell of Ch 8 (A-140; H and O with ENDF/B-VIII.0 group cross
sections, Al free-atom, U-238 potential scattering, true mass ratios), over the
prompt fission spectrum and over each delayed group spectrum. With the
ANL buckling the fast non-leakage probabilities <exp(-B^2 tau)> give the
leakage part of the importance ratio gamma = beta_eff / beta (A-224).
"""
from __future__ import annotations

import math

import numpy as np

from common import ch08_common, data, endf8, spectra
from homayoun.report import Report


def tau_of(Etab, Gtab, E, Ec):
    return np.interp(Ec, Etab, Gtab) - np.interp(E, Etab, Gtab)


def cell_age_table():
    """Chapter 8's age table of the HRR-like mixture, built exactly as Ch 8's
    WE 8-6 (we6_nonleakage.solve): H and O from ENDF/B-VIII.0 groups, Al with
    its free-atom scattering, U-238 with the potential scattering 4 pi R^2,
    true mass ratios (D-902). Its prompt-spectrum mean age is Ch 8's
    hand-over value 39.64 cm^2."""
    c8 = ch08_common()
    mix = c8.mixture()
    comp = [("H-1", mix["H-1"]), ("O-16", mix["O-16"])]
    barn = 1e-24
    sp8 = 4 * math.pi * (c8.u238_resonances()[2] / 10) ** 2     # barns
    extra = [(c8.MASS_RATIO["Al-27"],
              mix["Al-27"] * barn * c8.nxv("Al-27", "sigma_s_free")),
             (c8.MASS_RATIO["U-238"], mix["U-238"] * barn * sp8)]
    return c8, c8.age_table(comp, extra)


def averages(Etab, Gtab, B2, Ec):
    """Spectrum averages of tau and of exp(-B2 tau): prompt, delayed groups."""
    c8 = ch08_common()
    Ep, cp = c8.pfns()
    m = (Ep > Ec) & (Ep <= c8.AGE_TOP)
    tp = tau_of(Etab, Gtab, Ep[m], Ec)
    w = cp[m]
    tau_p = float(np.trapezoid(w * tp, Ep[m]) / np.trapezoid(w, Ep[m]))
    P_p = float(np.trapezoid(w * np.exp(-B2 * tp), Ep[m]) / np.trapezoid(w, Ep[m]))
    groups = []
    for E, chi in spectra():
        mid = 0.5 * (E[:-1] + E[1:])
        wt = chi[:-1] * np.diff(E)
        ok = mid > Ec
        t = tau_of(Etab, Gtab, mid[ok], Ec)
        groups.append((float(np.sum(wt[ok] * t) / np.sum(wt[ok])),
                       float(np.sum(wt[ok] * np.exp(-B2 * t)) / np.sum(wt[ok]))))
    return tau_p, P_p, groups


# [start: solve]
def solve():
    c8, (Etab, Gtab) = cell_age_table()
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    B2 = float(data.reg("hrr.anl_buckling_cm2"))
    tau_p, P_p, groups = averages(Etab, Gtab, B2, Ec)
    a = endf8().b / endf8().beta
    tau_d = float(np.dot(a, [g[0] for g in groups]))
    P_d = float(np.dot(a, [g[1] for g in groups]))
    tau_2MeV = float(tau_of(Etab, Gtab, 2.0e6, Ec))
    tau_500k = float(tau_of(Etab, Gtab, 5.0e5, Ec))
    return dict(B2=B2, Ec=Ec, tau_p=tau_p, P_p=P_p, groups=groups, a=a,
                tau_d=tau_d, P_d=P_d, gamma=P_d / P_p,
                tau_2MeV=tau_2MeV, tau_500k=tau_500k)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Fermi age to %.3g eV, HRR-like LEU cell (Ch 8 mixture)" % s["Ec"])
    r.kv("tau from 2 MeV", s["tau_2MeV"], ".2f", "cm^2")
    r.kv("tau from 0.5 MeV", s["tau_500k"], ".2f", "cm^2")
    r.kv("prompt spectrum <tau>", s["tau_p"], ".2f", "cm^2")
    r.table(["delayed group", "a_i", "<tau> cm^2", "<exp(-B2 tau)>"],
            [[i + 1, s["a"][i], g[0], g[1]] for i, g in enumerate(s["groups"])],
            ["d", ".4f", ".2f", ".4f"])
    r.kv("delayed, weighted <tau>", s["tau_d"], ".2f", "cm^2")
    r.line()
    r.kv("buckling B^2 (ANL)", s["B2"], ".4e", "1/cm^2")
    r.kv("prompt non-leakage P_p", s["P_p"], ".4f")
    r.kv("delayed non-leakage P_d", s["P_d"], ".4f")
    r.kv("leakage factor gamma = P_d/P_p", s["gamma"], ".4f")
    r.save("companion/ch12/expected/l_beta_eff.txt")


if __name__ == "__main__":
    main()
