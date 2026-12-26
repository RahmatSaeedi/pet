"""Lesson e-fit: fitting a Gumbel law to 30 annual maxima, the return level, its confidence band.

Three fitting routes (moments, maximum likelihood, least squares on four plotting-position
conventions), the delta-method band from the Fisher information, a parametric bootstrap
of the same band, and the coverage of the 95 % band when the data come from a GEV with a
small positive shape (the Gumbel fit is then slightly wrong, which is the realistic case).
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

TS = (100.0, 10000.0)


# [start: mle]
def gumbel_mle(x):
    """Gumbel ML: scale b solves
    b = mean(x) - sum(x w)/sum(w), w = exp(-x/b); then
    loc = -b ln(mean(w)). w is shifted by min(x) for numerical safety."""
    from scipy.optimize import brentq
    x = np.asarray(x, float)

    def g(b):
        w = np.exp(-(x - x.min()) / b)
        return b - x.mean() + (x * w).sum() / w.sum()

    b = brentq(g, 1e-4 * x.std(), 10 * x.std() + 1)
    w = np.exp(-(x - x.min()) / b)
    return x.min() - b * math.log(w.mean()), b
# [end: mle]


def info_numeric():
    """Expected Fisher information of one Gumbel observation (scale = 1, loc = 0), by quadrature
    of the score products against the density: I_jk = E[s_j s_k]."""
    x = np.linspace(-6, 40, 400001)
    pdf = np.exp(-x - np.exp(-x))
    s_loc = (1 - np.exp(-x))           # d ln f / d loc
    s_sc = -1.0 + x * (1 - np.exp(-x))  # d ln f / d scale at scale 1
    out = np.empty((2, 2))
    for i, a in enumerate((s_loc, s_sc)):
        for j, b in enumerate((s_loc, s_sc)):
            out[i, j] = float(np.trapezoid(a * b * pdf, x))
    return out


def main():
    r = Report()
    x = c.flood_record()
    n = len(x)
    r.line(f"record: n = {n} annual maxima [m], mean {x.mean():.3f}, sd {x.std(ddof=1):.3f}, "
           f"max {x.max():.3f}")
    r.line()
    I = info_numeric()
    g1 = 1 - m.EULER
    r.line("Fisher information per observation (scale 1): numeric against closed form")
    r.table(["entry", "numeric", "closed form"],
            [["I_loc,loc", I[0, 0], 1.0], ["I_loc,scale", I[0, 1], -g1],
             ["I_scale,scale", I[1, 1], g1 * g1 + math.pi ** 2 / 6]], ["s", ".6f", ".6f"])
    inv = np.linalg.inv(I)
    r.line("inverse (variance factors): " + ", ".join(f"{v:.4f}" for v in (inv[0, 0], inv[0, 1], inv[1, 1])))
    r.line("closed form 1.1087, 0.2570, 0.6079 = (6/pi^2) [(1-g)^2 + pi^2/6, 1-g, 1]")
    c.publish(fit_info_err=float(np.abs(I - np.array([[1, -g1], [-g1, g1 * g1 + math.pi ** 2 / 6]])).max()))
    r.line()
    fits = {"moments": m.gumbel_fit_mom(x), "max. likelihood": gumbel_mle(x)}
    for nm in m.PLOT_POS:
        fits["LS " + nm] = m.gumbel_fit_pp(x, nm)
    rows = []
    for nm, (loc, sc) in fits.items():
        rows.append([nm, loc, sc] + [m.return_level(loc, sc, T) for T in TS])
    r.table(["route", "loc", "scale", "x(100 a)", "x(1e4 a)"], rows, ["s", ".4f", ".4f", ".3f", ".3f"])
    tr = [c.flood_truth(T) for T in TS]
    r.line(f"truth of the generating GEV (xi = {c.FLOOD['xi_true']}): x(100 a) = {tr[0]:.3f}, x(1e4 a) = {tr[1]:.3f}")
    spread = [max(row[3 + i] for row in rows) - min(row[3 + i] for row in rows) for i in range(2)]
    r.line(f"spread of the five routes: {spread[0]:.3f} m at 100 a, {spread[1]:.3f} m at 1e4 a")
    # the likelihood equations by repeated substitution, as a reader can do it from the printed table
    sb = math.sqrt(6) / math.pi * x.std(ddof=1)
    it = [sb]
    for _ in range(40):
        e = np.exp(-x / it[-1])
        it.append(float(x.mean() - (x * e).sum() / e.sum()))
    mu = -it[-1] * math.log(float(np.exp(-x / it[-1]).mean()))
    r.line("scale by substitution, from the moments value: " + ", ".join(f"{v:.3f}" for v in it[:8]) + f" ... {it[-1]:.4f}; loc {mu:.4f}")
    # the year 1998: how rare the second engineer's law calls it, and both answers without it
    la, sa = fits["max. likelihood"]
    pt = 1 - math.exp(-math.exp(-(x.max() - la) / sa))
    r.line(f"largest value {x.max():.2f} m under the ML law: return period {1 / pt:.0f} a, probability of one such year or more in {n}: {1 - (1 - pt) ** n:.3f}")
    w = np.delete(x, x.argmax())
    a1, b1 = m.gumbel_fit_pp(w, "weibull")
    a2, b2 = gumbel_mle(w)
    y4 = m.y_of_T(1e4)
    r.line(f"without it, x(1e4 a): line {a1 + b1 * y4:.2f}, ML {a2 + b2 * y4:.2f} m, difference {a1 + b1 * y4 - a2 - b2 * y4:.2f} m")
    c.publish(fit_big=[1 / pt, 1 - (1 - pt) ** n], fit_no98=[a1 + b1 * y4, a2 + b2 * y4])
    c.publish(fit_loc=fits["max. likelihood"][0], fit_scale=fits["max. likelihood"][1],
              fit_x100=rows[1][3], fit_x1e4=rows[1][4], fit_spread100=spread[0], fit_spread1e4=spread[1],
              fit_truth100=tr[0], fit_truth1e4=tr[1])
    r.line()
    loc, sc = fits["max. likelihood"]
    r.line("95 % band of the ML return level: delta method (Fisher) and parametric bootstrap")
    rng = np.random.default_rng(4210)
    B = 4000
    boots = np.empty((B, 2))
    for i in range(B):
        xb = loc - sc * np.log(-np.log(rng.random(n)))
        lb, sb = gumbel_mle(xb)
        boots[i] = (lb, sb)
    rows = []
    for T in TS:
        y = m.y_of_T(T)
        xt = loc + sc * y
        se = sc * math.sqrt(m.var_factor(y) / n)
        xb_ = boots[:, 0] + boots[:, 1] * y
        lo, hi = np.percentile(xb_, [2.5, 97.5])
        rows.append([T, xt, se, xt - 1.96 * se, xt + 1.96 * se, lo, hi, float(np.std(xb_, ddof=1))])
    r.table(["T", "x_T", "se delta", "lo delta", "hi delta", "lo boot", "hi boot", "se boot"], rows,
            [".0f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line(f"bootstrap: B = {B} resamples of n = {n}; its own se of the band edge is of order sd/sqrt(B)")
    c.publish(fit_B=B, fit_se100=rows[0][2], fit_se1e4=rows[1][2], fit_seboot100=rows[0][7], fit_seboot1e4=rows[1][7],
              fit_lo100=rows[0][3], fit_hi100=rows[0][4], fit_lo1e4=rows[1][3], fit_hi1e4=rows[1][4])
    r.line()
    reps = 2000
    cover = np.zeros(2)
    bias = np.zeros(2)
    xs = [[], []]      # fitted levels, one per replicate
    ses = [[], []]     # delta-method se of each replicate (itself random)
    rng = np.random.default_rng(4211)
    from scipy.stats import genextreme
    for i in range(reps):
        xr = genextreme.rvs(c=-c.FLOOD["xi_true"], loc=c.FLOOD["loc_m"], scale=c.FLOOD["scale_m"], size=n, random_state=rng)
        lr, sr = gumbel_mle(xr)
        for k, T in enumerate(TS):
            y = m.y_of_T(T)
            xt = lr + sr * y
            se = sr * math.sqrt(m.var_factor(y) / n)
            cover[k] += abs(xt - tr[k]) < 1.96 * se
            bias[k] += xt - tr[k]
            xs[k].append(xt)
            ses[k].append(se)
    cover /= reps
    bias /= reps
    r.line(f"{reps} repeated records from the TRUE GEV (xi = {c.FLOOD['xi_true']}), Gumbel fit by ML each time")
    r.line(f"coverage of the nominal 95 % delta band: {cover[0]:.3f} at 100 a, {cover[1]:.3f} at 1e4 a")
    r.line(f"mean error of the Gumbel level: {bias[0]:+.3f} m at 100 a, {bias[1]:+.3f} m at 1e4 a")
    r.line(f"binomial se of a coverage near 0.95 with {reps} repeats: {math.sqrt(0.95 * 0.05 / reps):.4f}")
    # what makes the band fail: (1) the real sampling sd of the level against the delta se (the delta se is
    # built under a Gumbel truth, the data are GEV); (2) se_i is itself random and correlated with the level;
    # the pivot t = (x_T - truth)/se_i then has a mean and sd, and a normal on those two moments gives the coverage.
    from scipy.stats import norm
    piv = {}
    for k, T in enumerate(TS):
        xa, sa = np.array(xs[k]), np.array(ses[k])
        sd_x = float(np.std(xa, ddof=1))
        rho = float(np.corrcoef(xa, sa)[0, 1])
        t = (xa - tr[k]) / sa
        mt, st = float(t.mean()), float(t.std(ddof=1))
        cov_n = float(norm.cdf((1.96 - mt) / st) - norm.cdf((-1.96 - mt) / st))
        piv[k] = (sd_x, float(sa.mean()), rho, mt, st, cov_n)
        r.line(f"T = {T:.0f} a: sd of x_T over the {reps} records {sd_x:.3f} m, mean se_delta {sa.mean():.3f} m, "
               f"sd/se {sd_x / sa.mean():.2f}, corr(x_T, se_i) {rho:+.3f}")
        r.line(f"   pivot (x_T - truth)/se_i: mean {mt:+.3f}, sd {st:.3f}; normal on those moments gives coverage "
               f"{cov_n:.3f} (observed {cover[k]:.3f})")
    c.publish(fit_sd100=piv[0][0], fit_sd1e4=piv[1][0], fit_sdratio100=piv[0][0] / piv[0][1],
              fit_sdratio1e4=piv[1][0] / piv[1][1], fit_rho100=piv[0][2], fit_rho1e4=piv[1][2],
              fit_pivmean1e4=piv[1][3], fit_pivsd1e4=piv[1][4], fit_pivcov100=piv[0][5], fit_pivcov1e4=piv[1][5])
    c.publish(fit_cover100=float(cover[0]), fit_cover1e4=float(cover[1]), fit_bias100=float(bias[0]),
              fit_bias1e4=float(bias[1]), fit_reps=reps)
    ps = np.sort(x)
    r.save(c.out("l_fit"))


if __name__ == "__main__":
    main()
