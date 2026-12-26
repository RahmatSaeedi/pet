"""Lesson sec-ch30-f-fit: weighted least squares on decay counts.

    python companion/ch30/l_f_fit.py
"""
import math

import numpy as np

import common as c
import lib_f as f
import model as m
from common import Report, write_csv
from homayoun import data


def main() -> None:
    rep = Report()
    # hand example: five intervals
    t = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    n = np.array([4012.0, 2790.0, 2010.0, 1385.0, 1004.0])
    y = np.log(n)
    sw, sx, sxx = n.sum(), (n * t).sum(), (n * t * t).sum()
    sy, sxy = (n * y).sum(), (n * t * y).sum()
    d = sw * sxx - sx * sx
    s = (sw * sxy - sx * sy) / d
    c0 = (sxx * sy - sx * sxy) / d
    rep.line("Hand example: t = 1..5 (units of 10 min), N as given")
    rep.table(["t", "N", "ln N", "w t", "w t^2", "w ln N", "w t ln N"],
              [[a, b, cc, b * a, b * a * a, b * cc, b * a * cc]
               for a, b, cc in zip(t, n, y)],
              [".0f", ".0f", ".4f", ".0f", ".0f", ".2f", ".2f"])
    rep.kv("Sw", sw, ".0f")
    rep.kv("Sx", sx, ".0f")
    rep.kv("Sxx", sxx, ".0f")
    rep.kv("Sy", sy, ".3f")
    rep.kv("Sxy", sxy, ".3f")
    rep.kv("D = Sw Sxx - Sx^2", d, ".0f")
    rep.kv("slope s", s, ".5f")
    rep.kv("intercept c", c0, ".4f")
    rep.kv("u(s) = sqrt(Sw/D)", math.sqrt(sw / d), ".5f")
    th, uth, lam, ulam, chi2, dof, res = f.fit_half_life(t, n)
    rep.kv("T1/2 = ln2/lam", th, ".3f", "intervals")
    rep.kv("u(T1/2)", uth, ".3f", "intervals")
    rep.kv("chi2 (dof 3)", chi2, ".3f")
    rep.line()
    # the Ga-68 record
    r = c.t30("halflife_record")
    lam_t = c.lam_s("Ga-68")
    delta, nint, r0 = r["interval_s"], r["n_intervals"], r["rate0_cps"]
    mu = f.interval_counts(r0, lam_t, delta, nint)
    rng = np.random.default_rng(r["seed"])
    cts = rng.poisson(mu).astype(float)
    tm = f.midpoints(delta, nint)
    rep.line("Ga-68 record: 18 intervals of 600 s, rate at start 20 cps")
    rep.kv("true T1/2 (ENSDF 67.71)", m.LN2 / lam_t / 60, ".2f", "min")
    rep.kv("total counts", cts.sum(), ".0f")
    rep.kv("counts in first interval", cts[0], ".0f")
    rep.kv("last interval", cts[-1], ".0f")
    th, uth, lam, ulam, chi2, dof, res = f.fit_half_life(tm, cts)
    rep.kv("lambda", lam, ".4e", "1/s")
    rep.kv("u(lambda)", ulam, ".3e", "1/s")
    rep.kv("T1/2 fit", th / 60, ".3f", "min")
    rep.kv("u(T1/2) fit", uth / 60, ".3f", "min")
    ref = data.nuc("Ga-68")["half_life"]
    z = m.compare_en(th / 60, uth / 60, ref["value"], ref["unc"])
    rep.kv("reference T1/2", ref["value"], ".2f", "min")
    rep.kv("u reference", ref["unc"], ".2f", "min")
    rep.kv("z = (T-Tref)/sqrt(u^2+uref^2)", z, ".2f")
    alt = data.nuc("Ga-68")["alt_nubase2020"]
    rep.kv("z against NUBASE2020 67.842(16)",
           m.compare_en(th / 60, uth / 60, alt["value"], alt["unc"]), ".2f")
    rep.kv("chi2", chi2, ".2f")
    rep.kv("dof", dof, "d")
    rep.kv("chi2 / dof", chi2 / dof, ".3f")
    pu = np.polyfit(tm, np.log(cts), 1)
    rep.kv("unweighted line: T1/2", m.LN2 / (-pu[0]) / 60, ".3f", "min")
    rep.kv("weights ratio first/last", cts[0] / cts[-1], ".1f")
    rep.kv("diff of T from Tref, base Tref", (th / 60 / ref["value"] - 1) * 100,
           ".2f", "%")
    rep.line()
    # the exact midpoint scaling
    x = lam_t * delta / 2
    rep.line("Exact interval counts: N = R0 delta e^{-lam t_mid} sinh(x)/x")
    rep.kv("x = lam delta / 2", x, ".5f")
    rep.kv("sinh(x)/x", math.sinh(x) / x, ".6f")
    rep.kv("expected N first", mu[0], ".1f")
    rep.kv("R0 delta e^{-lam tm} sinh(x)/x", r0 * delta * math.exp(-lam_t * tm[0])
           * math.sinh(x) / x, ".1f")
    rep.line()
    # dead time bias
    tau = c.t30("hpge")["pulse_dead_us"] * 1e-6
    rep.line("Dead time on a fast source, tau = 8 us, non-paralyzable")
    rows = []
    for r0b in (2.0e3, 1.0e4, 2.5e4, 5.0e4):
        mm = f.counts_dead_time(r0b, lam_t, delta, nint, tau)
        thb, uthb, *_ = f.fit_half_life(tm, mm)
        rows.append([r0b, r0b * tau, thb / 60, (thb / (m.LN2 / lam_t) - 1) * 100])
    rep.table(["R0 cps", "R0 tau", "T1/2 min", "bias %"], rows,
              [".0f", ".3f", ".2f", ".2f"])
    rep.line()
    rep.line("Design: relative u(T1/2) from the expected counts, 20 cps start")
    rows = []
    for nn in (6, 9, 18, 27, 36):
        tt = f.midpoints(delta, nn)
        thd, ud, *_ = f.fit_half_life(tt, f.interval_counts(r0, lam_t, delta, nn))
        rows.append([nn, nn * delta / (m.LN2 / lam_t), ud / thd * 100])
    rep.table(["n", "T/T1/2", "u/T1/2 %"], rows, ["d", ".2f", ".3f"])
    rep.save("companion/ch30/expected/l_f_fit.txt")
    write_csv("diagrams/data/ch30-halflife.csv", ["t", "N", "fit"],
              [[float(a), float(b), float(math.exp(math.log(cts[0]) - lam * (a - tm[0])))]
               for a, b in zip(tm, cts)])


if __name__ == "__main__":
    main()
