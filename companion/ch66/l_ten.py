r"""Chapter 66, what ten ages can say (A-1318): the quarter-renewal count from samples of n ages; pieces that are still
running; two kinds of piece in one record; the bound on a constant rate and its coverage.  Raw strings only."""
import math

import numpy as np
from scipy import stats

import common as c
import l_quarter as lp
import model as m

MAIN = __name__ == "__main__"
rng = np.random.default_rng(6613)
M = 40000


def ratios(k, n):
    """failures per day under renewal at 60 d divided by failures per day without, both counted from n ages"""
    eta = lp.MEAN / math.gamma(1 + 1 / k)
    a = eta * rng.weibull(k, (M, n))
    return ((a < lp.T0).sum(1) / np.minimum(a, lp.T0).sum(1)) / (n / a.sum(1))


r = c.Rep()
r.line("Ratio q = failures with renewal at 60 d / failures without, from n ages")
r.line("true part        n    true q   5 %    50 %    95 %   P(q<1/2)  P(q>1)")
TEN = {}
if MAIN:
    for nm in ("washer", "card", "valve"):
        k = lp.SHAPE[nm]
        tq = lp.W[nm][0] / lp.W[nm][1]
        for n in (5, 10, 20, 50):
            q = ratios(k, n)
            p = np.percentile(q, [5, 50, 95])
            TEN[(nm, n)] = [tq, *p, float((q < 0.5).mean()), float((q > 1).mean())]
            r.line(f"{nm:10s} {n:7d}   {tq:7.2f} {p[0]:6.2f} {p[1]:7.2f} {p[2]:7.2f} {(q < 0.5).mean():9.3f} {(q > 1).mean():8.3f}")
    r.line("")
    r.line("Weibull shape from ten ages (maximum likelihood), 2000 samples each: 5 %, 50 %, 95 %")

    def mle(a):
        la = np.log(a)
        lo, hi = 0.05, 80.0
        for _ in range(60):
            k = math.sqrt(lo * hi)
            w = np.exp(k * (la - la.max()))
            g = (w * la).sum() / w.sum() - 1 / k - la.mean()
            lo, hi = (lo, k) if g > 0 else (k, hi)
        return k
    for nm in ("washer", "card", "valve"):
        k = lp.SHAPE[nm]
        s = [mle(rng.weibull(k, 10)) for _ in range(2000)]
        r.line(f"  true k {k:.1f}:  " + "  ".join(f"{x:.2f}" for x in np.percentile(s, [5, 50, 95])))
    r.line("  the three lists themselves: " + "  ".join(f"{nm} {mle(np.array(a, float)):.2f}" for nm, a in lp.AGES.items()))

    r.line("")
    r.line("Pieces still running: 40 washers installed on one day, record closed after some days")
    r.line("(mean of the ages of the failed ones; days run / failures; true mean 120)")
    k = lp.SHAPE["washer"]
    for nm, kk in (("washer", k), ("card", 1.0)):
        for H in (60, 100, 150):
            a = lp.MEAN / math.gamma(1 + 1 / kk) * rng.weibull(kk, (M, 40))
            f = a < H
            ok = f.any(1)
            mf = np.where(f, a, 0).sum(1)[ok] / f.sum(1)[ok]
            tt = np.minimum(a, H).sum(1)[ok] / f.sum(1)[ok]
            r.line(f"  {nm:7s} closed at {H:3d} d: failed ones {mf.mean():6.1f}   days run / failures {np.median(tt):7.1f} (median)")

    r.line("")
    r.line("Two kinds of card in one record, each with a constant rate, half and half")
    l1, l2 = 1 / 20.0, 1 / 220.0
    for t in (0, 20, 60, 120, 240):
        w1, w2 = math.exp(-l1 * t), math.exp(-l2 * t)
        r.line(f"  age {t:3d} d: share of weak ones {w1 / (w1 + w2):.3f}   hazard {(l1 * w1 + l2 * w2) / (w1 + w2):.4f} per d")

r.line("")
n, T, cl = int(c.RD["failures"]), c.RD["systems"] * c.RD["years"] * c.RD["hours_per_year"], c.RD["conf"]
up, lo = m.chi2_upper(n, T, cl), m.chi2_lower(n, T, cl)
r.kv("exposure", T, ".0f", "h")
r.kv("3 failures: n/T", 1e5 * n / T, ".3f", "per 1e5 h")
r.kv("upper 90 % bound", 1e5 * up, ".3f", "per 1e5 h")
r.kv("lower 90 % bound", 1e5 * lo, ".3f", "per 1e5 h")
r.kv("check: P(N <= 3) at the upper bound", float(stats.poisson.cdf(n, up * T)), ".4f")


def coverage(mu):
    """exact P(upper bound > true rate) when the count is Poisson(mu): sum over the counts whose bound exceeds mu"""
    ks = np.arange(0, 400)
    b = stats.chi2.ppf(cl, 2 * ks + 2) / 2
    return float(stats.poisson.pmf(ks[b >= mu], mu).sum())


r.line("exact coverage of the upper bound against the true expected count")
COV = {mu: coverage(mu) for mu in (0.5, 1, 2, 3, 6.05, 10, 30, 100)}
r.line("  " + "  ".join(f"{k}: {v:.3f}" for k, v in COV.items()))
g = [coverage(x) for x in np.linspace(0.01, 60, 6000)]
r.kv("lowest coverage, expected count 0 to 60", min(g), ".4f")
r.kv("highest, expected count 2.31 to 60", max(coverage(x) for x in np.linspace(2.31, 60, 4000)), ".4f")
if MAIN:
    r.save(c.out("l_ten"))
