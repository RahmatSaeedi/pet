"""WE 16-7 (N): from resonance parameters to a temperature-dependent group
cross section — U-238 capture in the 3-10 eV group (A-304).

Steps: (1) points needed to linearize the 6.674 eV level at 0 K and after
broadening (psi-broadened single-level sum, the Chapter 8 slbw); (2) the
self-shielded group capture at the lattice dilution sigma0 = 522 b
(Chapter 9) for five temperatures; (3) its growth with sqrt(T) (the
Doppler effect of Chapter 13, here from processed data).
"""
from __future__ import annotations

import math

import numpy as np

from common import model, reg, u238_awr, u238_radius_fm, u238_rows
from homayoun.report import Report
from p_data import band_data, m8

TEMPS = [293.6, 400.0, 600.0, 900.0, 1200.0]


def capture_at(t_k):
    res = [[r[0], r[2], r[3]] for r in u238_rows() if r[0] > 0]
    return lambda e: float(m8.slbw(np.atleast_1d(e), res, u238_awr(), u238_radius_fm(),
                                   t_k)[0][0])


# [start: solve]
def shielded(t_k, s0):
    """Group-average U-238 capture, flux 1/(sigma_t + sigma0) per unit
    lethargy (narrow-resonance weighting), and the infinite-dilution one."""
    lo, hi = reg("ch16.bondarenko_group")
    e, sc, st, du = band_data(lo, hi, t_k, 100000)
    inf_dil = float(np.sum(sc * du) / du.sum())
    return model.shielded_average(st, sc, du, s0), inf_dil


def sqrt_t_fit(temps, vals):
    """Least-squares line vals = a + b sqrt(T) (Chapter 2 least squares)."""
    x = np.sqrt(np.asarray(temps))
    b, a = np.polyfit(x, np.asarray(vals), 1)
    return a, b
# [end: solve]


def main():
    s0 = reg("ch16.sigma0_test")
    r = Report()
    r.line("WE 16-7: U-238 capture in the 3-10 eV group, from parameters to sigma(T)")
    rows = []
    for t in (1.0e-3, 293.6, 1200.0):
        f = capture_at(t)
        e, s = model.linearize(f, 3.0, 10.0, 1.0e-3, [6.674])
        rows.append([t, len(e), float(s.max())])
    r.table(["T K", "points (0.1 %)", "peak b"], rows, [".4g", "d", ".1f"])
    r.line("(T = 0.001 K stands for the unbroadened 0 K line shape)")
    r.line()
    vals, infs = [], []
    for t in TEMPS:
        v, inf = shielded(t, s0)
        vals.append(v)
        infs.append(inf)
    a, b = sqrt_t_fit(TEMPS, vals)
    rows = []
    for t, v, inf in zip(TEMPS, vals, infs):
        rows.append([t, math.sqrt(t), v, v / inf, a + b * math.sqrt(t), (v / vals[0] - 1) * 100])
    r.kv("dilution sigma0 (Chapter 9 lattice)", s0, ".0f", "b")
    r.table(["T K", "sqrt T", "sigma_c,eff b", "f", "fit a+b sqrtT", "change %"], rows,
            [".1f", ".3f", ".4f", ".4f", ".4f", "+.2f"])
    r.kv("fit a, b", f"{a:.4f} b, {b:.6f} b/sqrt(K)")
    r.kv("d ln sigma_eff / dT at 600 K", b / (2 * math.sqrt(600.0)) / (a + b * math.sqrt(600.0)),
         ".3e", "1/K")
    r.kv("infinite dilution, spread over T", f"{min(infs):.4f} ... {max(infs):.4f} b")
    r.save("companion/ch16/expected/we7_doppler.txt")


if __name__ == "__main__":
    main()
