"""Lesson d-hazint: the PSHA hazard integral, numerically, with a CONVERGENCE ESTIMATE.

lambda(z) = sum_i nu_i  integral integral P[Y > z | m, r] f(m) f(r) dm dr.
The magnitude integral uses Gauss-Legendre nodes on [m0, Mmax]; the distance
integral uses nodes in the position along the fault (line) or in r (disk).
The error of a published number is estimated from three resolutions, never from
one node-to-node difference (the integrand's smallest feature must be resolved).
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

GM = c.GM["pga"]


# [start: hazint]
def hazard(sources, z, coef, nm, nr):
    """Annual rate of exceeding z.

    Sum of nu * sum_ij w_m(i) w_r(j) P[Y>z | m_i, r_j]."""
    total = 0.0
    for s in sources:
        mg, wm, r, wr = m.source_nodes(s, nm, nr)
        mu = m.gmpe_mu_ln(mg[:, None], r[None, :], coef, s.get("h", 8.0))
        p = 1.0 - m.ndtr((math.log(z) - mu) / coef["sigma"])
        total += s["nu"] * float(np.einsum("i,j,ij->", wm, wr, p))
    return total
# [end: hazint]


def convergence(z, coef, ns):
    vals = [hazard(c.SOURCES, z, coef, n, n) for n in ns]
    ref = hazard(c.SOURCES, z, coef, 160, 160)
    return vals, ref


def estimate(vals):
    """Error estimate of the last value from the last three: geometric extrapolation
    e ~ d2 q/(1-q), q = d2/d1, d1 = |v1-v0|, d2 = |v2-v1|. Returns (est, q)."""
    d1, d2 = abs(vals[-2] - vals[-3]), abs(vals[-1] - vals[-2])
    if d1 == 0 or d2 == 0:
        return 0.0, 0.0
    q = d2 / d1
    return (d2 * q / (1 - q) if q < 1 else float("nan")), q


def main():
    r = Report()
    ns = (4, 8, 16, 32)
    for z in (0.2, 0.5, 1.0):
        vals, ref = convergence(z, GM, ns)
        r.line(f"z = {z} g, sigma = {GM['sigma']}: nodes (n in m, n in x or r)")
        rows = []
        for i, (n, v) in enumerate(zip(ns, vals)):
            d = abs(v - vals[i - 1]) / v if i else float("nan")
            rows.append([n, v, d, abs(v - ref) / ref])
        r.table(["n", "lambda [1/a]", "rel step", "true rel err"], rows,
                ["d", ".8e", ".2e", ".2e"])
        est, q = estimate(vals[-3:])
        r.line(f"estimate of the error of n = {ns[-1]} from the last three:")
        r.line(f"  ratio q = {q:.3f}, estimate = {est / vals[-1]:.2e} (relative)")
        r.line(f"  reference n = 160 gives true error {abs(vals[-1] - ref) / ref:.2e}")
        r.line()
    c.publish(hz_ref_z05=hazard(c.SOURCES, 0.5, GM, 160, 160))
    r.line("a narrow integrand: sigma = 0.05; the step in m is sigma/c1 = %.3f wide" % (0.05 / GM["c1"]))
    narrow = dict(GM)
    narrow["sigma"] = 0.05
    ns2 = (4, 8, 16, 32, 64, 128)
    vals, ref = convergence(0.5, narrow, ns2)
    ref2 = hazard(c.SOURCES, 0.5, narrow, 400, 400)
    rows = []
    for i, (n, v) in enumerate(zip(ns2, vals)):
        spacing = (c.FAULT["mu"] - c.FAULT["m0"]) / n
        if i >= 2:
            est_, q_ = estimate(vals[i - 2:i + 1])
            est_ = est_ / v
        else:
            est_, q_ = float("nan"), float("nan")
        rows.append([n, spacing / (0.05 / GM["c1"]), v, abs(v - ref2) / ref2, q_, est_])
    r.table(["n", "spac/width", "lambda [1/a]", "true rel err", "q", "est. err"], rows,
            ["d", ".2f", ".6e", ".2e", ".3f", ".2e"])
    r.line(f"reference n = 400 gives {ref2:.6e}")
    r.line("while spacing > width the steps are not geometric (q near or above 1) and")
    r.line("the estimate is not a bound: spacing must be below the narrowest feature.")
    c.publish(hz_narrow_err_n16=abs(vals[2] - ref2) / ref2, hz_narrow_err_n128=abs(vals[-1] - ref2) / ref2)
    r.line()
    # Monte Carlo
    rng = np.random.default_rng(4208)
    N = 4_000_000
    r.line(f"Monte Carlo of the same integral: N = {N} draws per source, sigma = {GM['sigma']}")
    rows = []
    zs = []
    for z in (0.2, 0.5, 1.0):
        q_ = hazard(c.SOURCES, z, GM, 32, 32)
        mc, se = m.hazard_mc(c.SOURCES, z, GM, N, rng)
        rows.append([z, q_, mc, se, (mc - q_) / se])
        zs.append((mc - q_) / se)
    r.table(["z [g]", "quadrature", "Monte Carlo", "se of MC", "diff/se"], rows,
            [".1f", ".6e", ".6e", ".2e", "+.2f"])
    c.publish(hz_mc_N=N, hz_mc_z=zs)
    r.save(c.out("l_hazint"))


if __name__ == "__main__":
    main()
