"""Lesson sec-ch30-d-peak: net peak area by the region-of-interest method
and by a Gaussian fit.

    python companion/ch30/l_d_peak.py
"""
import numpy as np
from scipy.optimize import curve_fit

import calib as k
import lib_d as d
import model as m
from common import Report, write_csv


def main() -> None:
    rep = Report()
    # 1. hand example: 7 channels, 5 on each side
    g, b1, b2, n, ms = 10540.0, 1310.0, 1150.0, 7, 5
    f = n / (2.0 * ms)
    net, u = m.roi_net(g, b1, b2, n, ms)
    rep.line("Hand example: G = 10540, B1 = 1310, B2 = 1150, n = 7, m = 5")
    rep.kv("factor n/(2m)", f, ".3f")
    rep.kv("background under the peak", f * (b1 + b2), ".1f", "counts")
    rep.kv("net area N", net, ".1f", "counts")
    rep.kv("variance G + f^2 (B1+B2)", u * u, ".1f")
    rep.kv("u(N)", u, ".2f", "counts")
    rep.kv("u(N)/N", u / net * 100, ".2f", "%")
    rep.line()
    # 2. Monte Carlo of the ROI estimator on an isolated peak at 400 keV
    fw = k.fwhm_hpge(400.0)
    chan = np.arange(0.5, 800.5, 1.0)
    area = 5000.0
    base = np.maximum(150.0 + 0.5 * (chan - 400.0), 1.0)
    mean = base + d.gauss_bins(chan, 400.5, area, fw)
    i0 = int(np.argmin(abs(chan - 400.5))) - 3
    rng = np.random.default_rng(3012)
    nt = 4000
    res = []
    for _ in range(nt):
        cts = rng.poisson(mean).astype(float)
        res.append(d.roi_from_counts(cts, i0, 7, 5)[3:])
    res = np.array(res)
    rep.line(f"Monte Carlo, isolated peak at 400 keV, FWHM {fw:.3f} keV")
    rep.kv("true area", area, ".0f")
    rep.kv("mean of N", res[:, 0].mean(), ".1f")
    rep.kv("empirical std of N", res[:, 0].std(ddof=1), ".1f")
    rep.kv("mean of the formula u", res[:, 1].mean(), ".1f")
    cover = np.mean(abs(res[:, 0] - area) <= res[:, 1])
    rep.kv("share within +-u (expect 0.683)", cover, ".3f")
    rep.line()
    # 3. curved baseline: exponential continuum, scale length L
    rep.line("Curved baseline: continuum 150 exp(-(E-400)/L), area 5000")
    rows = []
    for ell in (200.0, 50.0, 20.0):
        base_c = 150.0 * np.exp(-(chan - 400.0) / ell)
        mn = base_c + d.gauss_bins(chan, 400.5, area, fw)
        exp = d.roi_from_counts(mn, i0, 7, 5)
        rows.append([ell, exp[3], exp[3] - area, (exp[3] - area) / exp[4]])
    rep.table(["L keV", "N mean", "bias", "bias/u"], rows,
              [".0f", ".1f", ".1f", ".2f"])
    rep.line()
    # 4. a doublet: ROI sees the sum, the fit sees both
    mu1, mu2, a1, a2 = 400.5, 402.5, 20000.0, 4000.0
    base_d = np.maximum(200.0 + 0.3 * (chan - 400.0), 1.0)
    mean_d = base_d + d.gauss_bins(chan, mu1, a1, fw) + d.gauss_bins(chan, mu2, a2, fw)
    cts = np.random.default_rng(3013).poisson(mean_d).astype(float)
    j0 = int(np.argmin(abs(chan - 401.5))) - 6
    gs, bb1, bb2, ns, us = d.roi_from_counts(cts, j0, 13, 8)
    rep.line("Doublet 400.5 / 402.5 keV (separation 2 keV), true areas 20000, 4000")
    rep.kv("ROI of 13 channels: N (sum)", ns, ".0f")
    rep.kv("ROI u(N)", us, ".0f")
    sel = (chan > 380) & (chan < 425)
    x, y = chan[sel], cts[sel]

    def mdl(xx, a0, a1_, s1, s2):
        return d.two_gauss_model(xx, a0, a1_, s1, s2, mu1, mu2, fw)

    p, cov = curve_fit(mdl, x, y, p0=[200, 0, 15000, 3000],
                       sigma=np.sqrt(np.maximum(y, 1.0)), absolute_sigma=True)
    ps = np.sqrt(np.diag(cov))
    rep.kv("fit area line 1", p[2], ".0f")
    rep.kv("fit u line 1", ps[2], ".0f")
    rep.kv("fit area line 2", p[3], ".0f")
    rep.kv("fit u line 2", ps[3], ".0f")
    rep.kv("fit correlation of the two areas", cov[2, 3] / (ps[2] * ps[3]), ".3f")
    rep.kv("fit sum of areas", p[2] + p[3], ".0f")
    rep.kv("fit u of the sum", float(np.sqrt(cov[2, 2] + cov[3, 3] + 2 * cov[2, 3])),
           ".0f")
    rep.kv("chi2 / dof of the fit", float(np.sum(((y - mdl(x, *p)) / np.sqrt(np.maximum(y, 1))) ** 2)) / (len(y) - 4), ".3f")
    rep.save("companion/ch30/expected/l_d_peak.txt")
    write_csv("diagrams/data/ch30-doublet.csv", ["E", "counts", "fit"],
              [[float(a), float(b), float(c_)] for a, b, c_ in zip(x, y, mdl(x, *p))])
    # smooth curves for the figure: continuum + line 1, continuum + line 2, sum
    xx = np.arange(395.0, 408.0001, 0.1)
    q1, q2, q0 = p.copy(), p.copy(), p.copy()
    q1[3] = q2[2] = q0[2] = q0[3] = 0.0
    write_csv("diagrams/data/ch30-doublet-curves.csv", ["E", "line1", "line2", "sum", "base"],
              [[float(v) for v in r] for r in zip(xx, mdl(xx, *q1), mdl(xx, *q2), mdl(xx, *p), mdl(xx, *q0))])


if __name__ == "__main__":
    main()
