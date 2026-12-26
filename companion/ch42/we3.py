"""WE 42-3 (A): Gumbel level for a return period, by moments (hand route) and by ML, on a real published
record: 65 annual maxima of the sea level at Port Pirie (A-835), with the published GEV fit beside it."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize

import common as c
import model as m

Report = c.Report


def main():
    r = Report()
    P = c.PIRIE
    x = np.array(P["x_m"])
    n = len(x)
    mean, sd = float(x.mean()), float(x.std(ddof=1))
    sc = sd * math.sqrt(6) / math.pi
    loc = mean - m.EULER * sc
    r.line(f"Port Pirie, {P['first_year']}-{P['first_year'] + n - 1}: n = {n}, mean = {mean:.3f} m, sd = {sd:.3f} m, max = {x.max():.2f} m")
    r.line(f"moments: scale = {sc:.4f}, loc = {loc:.4f}")
    lm, sm = m.gumbel_fit_mle(x)
    r.line(f"ML Gumbel: loc = {lm:.4f}, scale = {sm:.4f}")
    g = minimize(m.gev_nll, [lm, sm, -0.01], args=(x,), method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 5000}).x
    r.line(f"ML GEV by our program: mu = {g[0]:.4f}, sigma = {g[1]:.4f}, xi = {g[2]:.4f}")
    r.line(f"published fit: mu = {P['gev_mu']}, sigma = {P['gev_sigma']}, xi = {P['gev_xi']}")
    rows = []
    for T in (100.0, 1e4):
        y = m.y_of_T(T)
        rows.append([T, T / n, y, loc + sc * y, lm + sm * y, sm * math.sqrt(m.var_factor(y) / n), m.gev_return_level(*g, T)])
    r.table(["T [a]", "T/n", "y_T", "moments", "ML Gumbel", "se", "ML GEV"], rows, [".0f", ".1f", ".3f", ".2f", ".2f", ".2f", ".2f"])
    # 95 % interval of the 10,000-year level by profile likelihood: fix the level, maximise over scale and shape
    from scipy.optimize import brentq
    lmax = -m.gev_nll(g, x)
    pp = -math.log1p(-1e-4)

    def drop(xt):
        def nll(th):
            sg, xi = th
            if sg <= 0 or abs(xi) < 1e-7:
                return 1e300
            v = m.gev_nll((xt - sg / xi * (pp ** (-xi) - 1), sg, xi), x)
            return v if math.isfinite(v) else 1e300
        best = min(minimize(nll, st, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 5000}).fun
                   for st in ((0.2, -0.05), (0.2, 0.05), (0.19, -0.12), (0.19, 0.15)))
        return lmax + best
    xh = m.gev_return_level(*g, 1e4)
    iv = [brentq(lambda t: drop(t) - 1.9207, 4.72, xh), brentq(lambda t: drop(t) - 1.9207, xh, 12.0)]
    r.line(f"profile likelihood, free shape: 95 % interval of the 10,000-year level {iv[0]:.2f} to {iv[1]:.2f} m")
    c.publish(we3_prof=[float(v) for v in iv])
    c.publish(we3=[mean, sd, sc, loc, lm, sm], we3_gev=[float(v) for v in g], we3_rows=[[float(v) for v in q] for q in rows])
    r.save(c.out("we3"))


if __name__ == "__main__":
    main()
