"""Lesson sec-ch30-d-spectrum: anatomy of a gamma spectrum.

    python companion/ch30/l_d_spectrum.py
"""
import numpy as np

import calib as k
import common as c
import lib_d as d
import model as m
from common import Report, write_csv


def main() -> None:
    rep = Report()
    rep.line("Compton edge E^2/(E + mc2/2) and backscatter peak, keV")
    rows = []
    for name, e in [("Tc-99m", 140.511), ("Lu-177", 208.3662),
                    ("Cs-137", 661.657), ("Na-22", 1274.537),
                    ("Co-60", 1332.492)]:
        rows.append([name, e, d.compton_edge(e), d.backscatter_energy(e)])
    rep.table(["line", "E", "E_edge", "E - E_edge"], rows,
              ["s", ".3f", ".2f", ".2f"])
    rep.line()
    s1, s2 = d.escape_peaks(1274.537)
    rep.line("Pair production, Na-22 1274.537 keV: escape peaks, keV")
    rep.kv("single escape  E - mc2", s1, ".1f", "keV")
    rep.kv("double escape  E - 2 mc2", s2, ".1f", "keV")
    rep.kv("pair threshold 2 mc2", 2 * d.MC2, ".1f", "keV")
    rep.line()
    # Klein-Nishina area check at 661.657 keV
    t = np.arange(0.05, 700, 0.1)
    area = float(np.sum(d.kn_dsigma_dt(t, 661.657)) * 0.1)
    rep.kv("KN integral (numerical) cm2", area, ".4e")
    rep.kv("KN total (closed form) cm2", d.kn_total(661.657), ".4e")
    rep.line()
    # synthetic Cs-137 spectrum in the teaching HPGe
    h = k.hp()
    e = 661.657
    a_bq, i_g, t_s = 2.0e4, 0.851, 600.0
    eps = k.eps_true(e)
    pt = m.peak_to_total(e, h["pt_floor"], h["pt_amp"], h["pt_scale_keV"])
    n_peak = a_bq * i_g * eps * t_s
    chan = np.arange(0.5, 800.5, 1.0)       # channel i covers i..i+1 keV
    mean = d.spectrum_mean(e, n_peak, pt, chan, k.fwhm_hpge, back_frac=0.03)
    bg = np.array([k.background_rate(x) for x in chan]) * t_s
    rng = np.random.default_rng(3011)
    counts = rng.poisson(mean + bg).astype(float)
    fw = k.fwhm_hpge(e)
    rep.line("Teaching HPGe, Cs-137 20 kBq, 600 s: spectrum regions")
    rep.kv("eps_p at 662 keV", eps, ".5f")
    rep.kv("P/T at 662 keV", pt, ".4f")
    rep.kv("expected peak counts n_peak", n_peak, ".0f")
    rep.kv("FWHM at 662 keV", fw, ".3f", "keV")
    reg = [("continuum", 20, 150), ("backscatter", 160, 210),
           ("continuum", 220, 440), ("edge", 440, 500),
           ("valley", 500, 640), ("peak +-2.5 FWHM", e - 2.5 * fw, e + 2.5 * fw),
           ("above peak", 690, 800)]
    tab = []
    for nm, lo, hi in reg:
        sel = (chan >= lo) & (chan < hi)
        tab.append([nm, f"{lo:.0f}-{hi:.0f}", int(sel.sum()),
                    counts[sel].sum(), counts[sel].sum() / sel.sum()])
    rep.table(["region", "keV", "chan", "counts", "per chan"], tab,
              ["s", "s", "d", ".0f", ".1f"])
    rep.save("companion/ch30/expected/l_d_spectrum.txt")
    write_csv("diagrams/data/ch30-spectrum.csv", ["E", "counts"],
              [[float(x), float(y)] for x, y in zip(chan, counts)], ".6g")


if __name__ == "__main__":
    main()
