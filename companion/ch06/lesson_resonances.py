"""Lesson 6-c: the first resonance of six nuclides (single-level parameters)
and the capture resonance integral built from the resonance parameters."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

NUC = ["U-238", "Au-197", "In-115", "Co-59", "Cd-113", "Lu-176"]


# [start: solve]
def first_level(nuc):
    r = inp.resonances(nuc)
    e0, j, gn, gg = next(x for x in r["rows"] if x[0] > 0)
    gj = m.spin_factor(j, r["spin"])
    gam = gn + gg
    s0 = m.peak_sigma0(e0, gn, gam, gj, r["awr"])
    delta = m.doppler_width(e0, 293.6, r["awr"])
    return dict(nuc=nuc, e0=e0, j=j, gj=gj, gn=gn, gg=gg, gam=gam, s0=s0,
                sc=s0 * gg / gam, delta=delta, zeta=gam / delta)


def resonance_integrals(nuc):
    """(one-level sum + 1/v tail, numerical 0 K integral, data I_g)."""
    r = inp.resonances(nuc)
    e_cd = inp.conv("E_cd_eV")
    top = max(x[0] for x in r["rows"])
    pos = [x for x in r["rows"] if x[0] > e_cd]
    s1 = sum(m.ri_one_level(e0, gn, gg, m.spin_factor(j, r["spin"]), r["awr"])
             for e0, j, gn, gg in pos)
    s0 = float(m.slbw_capture([m.E0], r["rows"], r["awr"], r["spin"])[0])
    tail = m.ri_1v_tail(s0, e_cd)
    e = m.log_grid(e_cd, top * 1.2, r["rows"], n_dec=300, n_res=300)
    sig = m.slbw_capture(e, r["rows"], r["awr"], r["spin"])
    num = m.resonance_integral(e, sig, e_cd, top * 1.2)
    return s1 + tail, num, tail, top, inp.xs(nuc, "I_g")
# [end: solve]


def main():
    r = Report()
    r.line("First positive resonance (ENDF/B-VIII.0 parameters; widths in meV)")
    r.line()
    lv = [first_level(n) for n in NUC]
    r.table(["nuclide", "E_r eV", "g_J", "Gn", "Gg", "sig_pk b", "sig_c,pk b",
             "Delta", "zeta"],
            [[x["nuc"], x["e0"], x["gj"], 1e3 * x["gn"], 1e3 * x["gg"], x["s0"],
              x["sc"], 1e3 * x["delta"], x["zeta"]] for x in lv],
            ["s", ".4g", ".3f", ".3g", ".4g", ".4g", ".4g", ".3g", ".3f"])
    r.line("Delta = Doppler width at 293.6 K (meV); zeta = Gamma/Delta")
    r.line()
    r.line("Capture resonance integral above 0.5 eV (b), 0 K, stored levels")
    rows = []
    for n in NUC:
        est, num, tail, top, data = resonance_integrals(n)
        rows.append([n, top, tail, est, num, data, 100 * (num / data - 1)])
    r.table(["nuclide", "E_top eV", "1/v tail", "one-level", "numeric", "data",
             "diff %"], rows, ["s", ".4g", ".4g", ".4g", ".4g", ".4g", "+.1f"])
    r.line("one-level = sum (pi/2) sig_pk Gg/E_r + 2 sigma0 sqrt(E0/0.5 eV)")
    r.line("(the tail term assumes a 1/v thermal cross section: it fails for")
    r.line("Cd-113 and Lu-176, whose thermal value comes from a level below")
    r.line("0.5 eV; Lu-176 levels are resolved only up to 102 eV)")
    r.save("companion/ch06/expected/lesson_resonances.txt")
    xs_energy_csv()


def xs_energy_csv():
    """Plot data: 0 K capture of U-238 and Au-197 from their levels, and
    the free-atom scattering of H-1 (constant) from 0.005 eV to 300 eV."""
    e = np.logspace(math.log10(0.005), math.log10(300.0), 2500)
    cols = {}
    for nuc in ("U-238", "Au-197"):
        rr = inp.resonances(nuc)
        g = np.unique(np.concatenate([e, m.log_grid(0.005, 300.0, rr["rows"],
                                                    n_dec=0, n_res=200)]))
        cols[nuc] = (g, m.slbw_capture(g, rr["rows"], rr["awr"], rr["spin"]))
    ge = np.unique(np.concatenate([cols["U-238"][0], cols["Au-197"][0]]))
    u = np.interp(ge, *cols["U-238"])
    a = np.interp(ge, *cols["Au-197"])
    h = np.full_like(ge, inp.xs("H-1", "sigma_s_free"))
    write_csv("diagrams/data/ch06-xs-energy.csv", ["E", "u238", "au197", "h1"],
              [[x, y, z, w] for x, y, z, w in zip(ge, u, a, h)], ".5g")


if __name__ == "__main__":
    main()
