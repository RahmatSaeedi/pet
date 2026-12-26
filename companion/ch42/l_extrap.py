"""Lesson e-extrap: what a 30-year record can and cannot say about the 10,000-year level.

Three quantified looseness measures: (1) the delta-method standard error as T grows,
(2) the profile-likelihood interval of the GEV shape and the return levels it allows,
(3) the gain from historical information (a censored 150-year period).
"""
from __future__ import annotations

import json
import math
import os
import warnings

import numpy as np
from scipy.stats import genextreme

import common as c
import model as m

Report = c.Report
warnings.filterwarnings("ignore", category=RuntimeWarning)

TS = (30.0, 100.0, 1000.0, 2475.0, 10000.0, 100000.0)


def hessian(f, th, h):
    n = len(th)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n)
            ej = np.zeros(n)
            ei[i], ej[j] = h[i], h[j]
            H[i, j] = (f(th + ei + ej) - f(th + ei - ej) - f(th - ei + ej) + f(th - ei - ej)) / (4 * h[i] * h[j])
    return H


def main():
    r = Report()
    x = c.flood_record()
    n = len(x)
    from l_fit import gumbel_mle
    loc, sc = gumbel_mle(x)
    r.line(f"ML Gumbel fit to n = {n}: loc = {loc:.4f} m, scale = {sc:.4f} m")
    r.line()
    r.line("how the standard error of the T-year level grows with T (delta method)")
    rows = []
    med = loc + sc * m.y_of_T(2.0)
    for T in TS:
        y = m.y_of_T(T)
        xt = loc + sc * y
        se = sc * math.sqrt(m.var_factor(y) / n)
        rows.append([T, T / n, y, math.sqrt(m.var_factor(y)), xt, se, 1.96 * se, 1.96 * se / (xt - med)])
    r.table(["T [a]", "T/n", "y_T", "sqrt(f)", "x_T [m]", "se [m]", "95% half", "half/(x-med)"], rows,
            [".0f", ".0f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line("sqrt(f) = sqrt(1.1087 + 0.5140 y + 0.6079 y^2); se = scale sqrt(f/n)")
    ratio = rows[4][5] / rows[1][5]
    r.line(f"se at 1e4 a over se at 100 a = {ratio:.3f}; the record length would have to grow "
           f"by {ratio ** 2:.2f} to give the 1e4-a level the precision the 100-a level has now")
    c.publish(ext_ratio_se=ratio, ext_ratio_n=ratio ** 2, ext_rows=[[float(v) for v in row] for row in rows])
    r.line()
    # (2) profile likelihood in the shape
    xis = np.round(np.arange(-0.40, 0.8001, 0.01), 4)
    start = (loc, sc)
    best = minimize_gev(x, start)
    prof = m.gev_profile(x, xis, start)
    lmax = max(max(p[3] for p in prof), -best[3])
    keep = [p for p in prof if 2 * (lmax - p[3]) <= 3.841]
    xi_lo, xi_hi = min(p[0] for p in keep), max(p[0] for p in keep)
    r.line(f"GEV ML: xi = {best[2]:+.3f}, loc = {best[0]:.3f}, scale = {best[1]:.3f}, "
           f"log-lik {-best[3]:.3f}")
    r.line(f"profile-likelihood 95 % interval of xi: [{xi_lo:+.2f}, {xi_hi:+.2f}] (grid step 0.01)")
    gum_ll = m.gumbel_loglik((loc, sc), x)
    r.line(f"log-lik of the Gumbel fit {gum_ll:.3f}; 2 (GEV - Gumbel) = {2 * (-best[3] - gum_ll):.3f} (chi2_1 95 %: 3.841)")
    r.line()
    r.line("the return level the data cannot exclude, at each shape on the profile")
    rows = []
    for p in prof:
        if abs(p[0] * 10 - round(p[0] * 10)) < 1e-6 and p[0] in (-0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
            ok = 2 * (lmax - p[3]) <= 3.841
            rows.append([p[0], p[1], p[2], p[3], m.gev_return_level(p[1], p[2], p[0], 100.0),
                         m.gev_return_level(p[1], p[2], p[0], 10000.0), "yes" if ok else "no"])
    r.table(["xi", "loc", "scale", "log-lik", "x(100 a)", "x(1e4 a)", "in 95%?"], rows,
            [".1f", ".3f", ".3f", ".2f", ".3f", ".3f", "s"])
    lv100 = [m.gev_return_level(p[1], p[2], p[0], 100.0) for p in keep]
    lv4 = [m.gev_return_level(p[1], p[2], p[0], 10000.0) for p in keep]
    r.line(f"over the 95 % shape interval: x(100 a) in [{min(lv100):.2f}, {max(lv100):.2f}] m, "
           f"x(1e4 a) in [{min(lv4):.2f}, {max(lv4):.2f}] m")
    r.line(f"Gumbel ML gives {loc + sc * m.y_of_T(100):.2f} and {loc + sc * m.y_of_T(1e4):.2f} m; "
           f"truth {c.flood_truth(100):.2f} and {c.flood_truth(1e4):.2f} m")
    r.line(f"width of the shape-uncertainty band: {max(lv100) - min(lv100):.2f} m at 100 a, "
           f"{max(lv4) - min(lv4):.2f} m at 1e4 a")
    c.publish(ext_xi_hat=best[2], ext_xi_lo=xi_lo, ext_xi_hi=xi_hi, ext_lr_gumbel=2 * (-best[3] - gum_ll),
              ext_band100=[min(lv100), max(lv100)], ext_band1e4=[min(lv4), max(lv4)],
              ext_gumbel100=loc + sc * m.y_of_T(100), ext_gumbel1e4=loc + sc * m.y_of_T(1e4))
    r.line()
    # (3) historical information
    rng = np.random.default_rng(c.FLOOD["seed"] + 100)
    hy = c.FLOOD["hist_years"]
    xh = genextreme.rvs(c=-c.FLOOD["xi_true"], loc=c.FLOOD["loc_m"], scale=c.FLOOD["scale_m"], size=int(hy), random_state=rng)
    thr = c.flood_truth(c.FLOOD["tr_hist"])
    ex = xh[xh > thr]
    r.line(f"historical period: {hy:.0f} a; perception threshold {thr:.3f} m (the {c.FLOOD['tr_hist']:.0f}-a level of the truth)")
    r.line(f"  {len(ex)} exceedances in the period: " + (", ".join(f"{v:.2f}" for v in ex) if len(ex) else "none"))
    loc2, sc2 = m.gumbel_fit_mle_hist(x, loc, sc, hy, len(ex), thr, ex)

    def nll_sys(th):
        return -m.gumbel_loglik(th, x)

    def nll_all(th):
        loc_, sc_ = th
        ll = m.gumbel_loglik(th, x) + (hy - len(ex)) * (-math.exp(-(thr - loc_) / sc_))
        if len(ex):
            ll += m.gumbel_loglik(th, ex)
        return -ll

    out = []
    for nm, f, th in (("systematic only", nll_sys, np.array([loc, sc])), ("with history", nll_all, np.array([loc2, sc2]))):
        H = hessian(f, th, [1e-3 * th[1], 1e-3 * th[1]])
        cov = np.linalg.inv(H)
        row = [nm, th[0], th[1]]
        for T in (100.0, 10000.0):
            y = m.y_of_T(T)
            g = np.array([1.0, y])
            row += [th[0] + th[1] * y, math.sqrt(g @ cov @ g)]
        out.append(row)
    r.table(["data", "loc", "scale", "x(100)", "se", "x(1e4)", "se"], out,
            ["s", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.line(f"se ratio (with history / systematic): {out[1][4] / out[0][4]:.3f} at 100 a, {out[1][6] / out[0][6]:.3f} at 1e4 a")
    se_chk = sc * math.sqrt(m.var_factor(m.y_of_T(10000.0)) / n)
    r.line(f"check: Hessian se of the systematic fit at 1e4 a = {out[0][6]:.4f}; Fisher-delta se = {se_chk:.4f}")
    # which of the two standard errors is closer to the truth? the truth is the sampling sd of the level, measured
    # by the parametric bootstrap of lesson e-fit (4000 resamples: 0.727 at 1e4 a). The Hessian se is itself a random
    # variable (observed information of ONE record), so repeat the comparison on 400 records from the fitted law.
    from l_fit import gumbel_mle as _mle
    y4 = m.y_of_T(10000.0)
    g4 = np.array([1.0, y4])
    rng2 = np.random.default_rng(c.FLOOD["seed"] + 200)
    hs, fs, xl = [], [], []
    for _ in range(400):
        xr = loc - sc * np.log(-np.log(rng2.random(n)))
        lr, sr = _mle(xr)
        thr_ = np.array([lr, sr])
        Hr = hessian(lambda th, xr=xr: -m.gumbel_loglik(th, xr), thr_, [1e-3 * sr, 1e-3 * sr])
        hs.append(math.sqrt(g4 @ np.linalg.inv(Hr) @ g4))
        fs.append(sr * math.sqrt(m.var_factor(y4) / n))
        xl.append(lr + sr * y4)
    hs, fs = np.array(hs), np.array(fs)
    sd_true = float(np.std(xl, ddof=1))
    with open(os.path.join(c.HERE, "expected", "valid.json"), encoding="utf-8") as fh:
        boot = json.load(fh)["fit_seboot1e4"]      # bootstrap sd of the 1e4-a level, lesson e-fit
    r.line(f"400 records from the fitted Gumbel (n = {n}): sd of the 1e4-a level {sd_true:.4f} m (the quantity both se estimate)")
    r.line(f"  Hessian se: mean {hs.mean():.4f}, sd {hs.std(ddof=1):.4f} ({100 * hs.std(ddof=1) / hs.mean():.0f} % noise); "
           f"Fisher se: mean {fs.mean():.4f}, sd {fs.std(ddof=1):.4f}")
    r.line(f"  this record: Hessian {out[0][6]:.4f} is {(out[0][6] - hs.mean()) / hs.std(ddof=1):+.2f} sd from the Hessian mean; "
           f"Fisher {se_chk:.4f} is {100 * (se_chk / boot - 1):+.1f} % from the bootstrap {boot:.4f}, Hessian {100 * (out[0][6] / boot - 1):+.1f} %")
    c.publish(ext_hess_mean400=float(hs.mean()), ext_hess_sd400=float(hs.std(ddof=1)), ext_fisher_mean400=float(fs.mean()),
              ext_fisher_sd400=float(fs.std(ddof=1)), ext_sd_true400=sd_true)
    c.publish(ext_hist_k=len(ex), ext_hist_thr=thr, ext_hist_loc=loc2, ext_hist_sc=sc2,
              ext_hist_se100=[out[0][4], out[1][4]], ext_hist_se1e4=[out[0][6], out[1][6]],
              ext_hist_x1e4=[out[0][5], out[1][5]], ext_hess_vs_fisher=out[0][6] / se_chk - 1)
    r.save(c.out("l_extrap"))


def minimize_gev(x, start):
    from scipy.optimize import minimize
    r = minimize(lambda t: m.gev_nll(t, x), [start[0], start[1], 0.05], method="Nelder-Mead",
                 options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 6000})
    return r.x[0], r.x[1], r.x[2], r.fun


if __name__ == "__main__":
    main()
