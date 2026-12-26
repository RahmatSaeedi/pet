"""Lesson 6-d: Doppler broadening of the U-238 6.67 eV capture resonance.

psi(zeta, x) is evaluated with the Faddeeva function and checked against a
direct numerical convolution of the 0 K line with the Gaussian kernel of the
free-gas model (eq-ch06-psi)."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv


# [start: solve]
def level():
    r = inp.resonances("U-238")
    e0, j, gn, gg = next(x for x in r["rows"] if x[0] > 0)
    gj = m.spin_factor(j, r["spin"])
    return e0, gn, gg, gj, r["awr"]


def capture(e, t_k):
    e0, gn, gg, gj, awr = level()
    return m.doppler_capture(e, [[e0, 0.5, gn, gg]], awr, 0.0, t_k)


def fwhm(e, s):
    half = s.max() / 2.0
    above = e[s >= half]
    return above[-1] - above[0]


def direct_convolution(e, t_k):
    """Gaussian convolution in energy of the 0 K psi line (check of psi)."""
    e0, gn, gg, gj, awr = level()
    gam = gn + gg
    delta = m.doppler_width(e0, t_k, awr)
    half = 40 * gam + 8 * delta
    y = np.linspace(e0 - half, e0 + half, 40001)
    line = 1.0 / (1.0 + (2 * (y - e0) / gam) ** 2)
    out = []
    for x in e:
        k = np.exp(-((x - y) / delta) ** 2) / (math.sqrt(math.pi) * delta)
        out.append(m.trapz(line * k, y))
    s0 = m.peak_sigma0(e0, gn, gam, gj, awr)
    return s0 * gg / gam * np.sqrt(e0 / np.asarray(e)) * np.array(out)


def solve():
    e0, gn, gg, gj, awr = level()
    e = np.linspace(e0 - 0.6, e0 + 0.6, 24001)
    rows = []
    for t in [0.0] + list(inp.reg("slowing06.temperatures_K")):
        s = capture(e, t)
        area = m.trapz(s, e)
        delta = m.doppler_width(e0, t, awr) if t > 0 else 0.0
        rows.append((t, delta, s.max(), fwhm(e, s), area))
    xs = np.array([e0 - 0.05, e0, e0 + 0.05])
    chk = (capture(xs, 293.6), direct_convolution(xs, 293.6))
    return e0, gn + gg, rows, xs, chk, e
# [end: solve]


def main():
    e0, gam, rows, xs, chk, e = solve()
    r = Report()
    r.line(f"U-238 level at {e0:.4f} eV, Gamma = {1e3 * gam:.2f} meV (0 K)")
    r.line("capture line inside E0 +- 0.6 eV (1/v background left out)")
    r.line()
    r.table(["T K", "Delta meV", "peak b", "FWHM meV", "area b eV", "area/area0"],
            [[t, 1e3 * d, p, 1e3 * w, a, a / rows[0][4]] for t, d, p, w, a in rows],
            [".1f", ".1f", ".4g", ".1f", ".4g", ".4f"])
    r.line()
    r.line("check of psi at 293.6 K: Faddeeva vs direct convolution (b)")
    r.table(["E eV", "Faddeeva", "convolution"],
            [[x, a, b] for x, a, b in zip(xs, chk[0], chk[1])], [".4f", ".5g", ".5g"])
    r.save("companion/ch06/expected/lesson_doppler.txt")
    ee = np.linspace(e0 - 0.25, e0 + 0.25, 501)
    cols = [capture(ee, t) for t in (0.0, 293.6, 1200.0)]
    write_csv("diagrams/data/ch06-doppler.csv", ["E", "t0", "t294", "t1200"],
              [[ee[i]] + [c[i] for c in cols] for i in range(ee.size)], ".5g")


if __name__ == "__main__":
    main()
