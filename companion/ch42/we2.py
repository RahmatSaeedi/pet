"""WE 42-2 (N): single-source-zone PSHA (fictional): the area source alone, binned by hand, then refined."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report
S = c.AREA
GM = c.GM["pga"]
Z = 0.30


# [start: binned]
def binned(n_m, n_r, z=Z):
    """Midpoint-bin PSHA: exact bin probabilities of the truncated G-R law and of the disk,
    ground-motion exceedance evaluated at the bin centres."""
    beta = m.beta_of_b(S["b"])
    me = np.linspace(S["m0"], S["mu"], n_m + 1)
    pm = np.diff(m.gr_cdf(me, beta, S["m0"], S["mu"]))
    re = np.linspace(0.0, S["radius"], n_r + 1)
    pr = np.diff((re / S["radius"]) ** 2)
    mc, rc = 0.5 * (me[1:] + me[:-1]), 0.5 * (re[1:] + re[:-1])
    mu = m.gmpe_mu_ln(mc[:, None], rc[None, :], GM, S["h"])
    p = 1.0 - m.ndtr((math.log(z) - mu) / GM["sigma"])
    return S["nu"] * float(np.einsum("i,j,ij->", pm, pr, p)), (mc, rc, pm, pr, p)
# [end: binned]


def main():
    r = Report()
    lam3, (mc, rc, pm, pr, p) = binned(3, 3)
    r.line(f"area source: nu = {S['nu']}/a, b = {S['b']}, Mmax = {S['mu']}, disk radius {S['radius']} km, z = {Z} g")
    r.line("the 3 x 3 hand grid: magnitude bins (centre, probability), distance bins")
    r.table(["M centre", "P(bin)"], [[a, b] for a, b in zip(mc, pm)], [".3f", ".5f"])
    r.table(["r centre [km]", "P(bin)"], [[a, b] for a, b in zip(rc, pr)], [".1f", ".5f"])
    mu = m.gmpe_mu_ln(mc[:, None], rc[None, :], GM, S["h"])
    r.line("median ln-PGA and P[PGA > z | m, r] at the nine centres")
    rows = []
    for i in range(3):
        for j in range(3):
            rows.append([mc[i], rc[j], float(np.exp(mu[i, j])), (math.log(Z) - mu[i, j]) / GM["sigma"], p[i, j], S["nu"] * pm[i] * pr[j] * p[i, j]])
    r.table(["M", "r", "median g", "(ln z-mu)/sig", "P exceed", "term [1/a]"], rows, [".3f", ".1f", ".4f", "+.3f", ".5f", ".3e"])
    r.line(f"sum of the nine terms = {lam3:.4e} per year")
    r.line()
    r.line("refine: n x n midpoint bins; the rule is second order, so each halving divides the error by about 4")
    ns = (3, 6, 12, 24, 48)
    vals = [binned(n, n)[0] for n in ns]
    ref = c.m.hazard([S], Z, GM, 64, 64)
    rows = []
    for i, (n, v) in enumerate(zip(ns, vals)):
        d = v - vals[i - 1] if i else float("nan")
        q = (vals[i - 1] - vals[i - 2]) / d if i >= 2 else float("nan")
        est = -d / (q - 1) if i >= 2 and q > 1.5 else float("nan")
        rows.append([n, v, d, q, est, v - ref])
    r.table(["n", "lambda [1/a]", "step", "step ratio", "est. error", "true error"], rows, ["d", ".5e", "+.2e", ".2f", "+.2e", "+.2e"])
    r.line(f"Gauss reference (64 x 64 nodes) = {ref:.5e}; est. error = -d_k/(q-1), q = d_(k-1)/d_k, valid once q is near 4")
    r.line(f"return period of z = {Z} g from this source alone: {1 / ref:.0f} a; with exceedance P over {c.LIFE['life_y']:.0f} a: {m.p_exceed(ref, c.LIFE['life_y']):.4f}")
    c.publish(we2_lam3=lam3, we2_ref=ref, we2_vals=vals)
    r.save(c.out("we2"))


if __name__ == "__main__":
    main()
