"""WE 18-4 (M): dead-time correction, paralyzable vs non-paralyzable.

The decaying-source record of the lesson (A-348) is fitted with BOTH models
as straight lines; the residuals choose the model; then one high observed
rate is corrected with each model (eq-ch02-nonpar, eq-ch02-par).

    python companion/ch18/we4_deadtime.py
"""
import math

import numpy as np

from common import Report, model, save, t18
from l_deadtime import decaying_record


def fit_par(ts, m, lam):
    """Paralyzable: ln m + lam t = ln n0 - tau n0 e^{-lam t}; a straight line
    in x = e^{-lam t}. Returns (n0, tau)."""
    x = np.exp(-lam * ts)
    y = np.log(m) + lam * ts
    a = np.vstack([np.ones_like(x), x]).T
    c, *_ = np.linalg.lstsq(a, y, rcond=None)
    n0 = math.exp(c[0])
    return n0, -c[1] / n0


def main() -> None:
    rep = Report()
    rec = t18("deadtime_record")
    lam = rec["decay_lambda_per_s"]
    ts, m = decaying_record(rec, rec["seed"] + 1)
    sig = np.sqrt(m * 60.0) / 60.0                     # Poisson, 60 s counts
    n0a, ta = model.decaying_source_line(ts, m, lam)
    n0b, tb = fit_par(ts, m, lam)
    rep.line("Fits of the decaying-source record (60 s counts)")
    rep.kv("non-paralyzable: n0", n0a, ".1f", "1/s")
    rep.kv("non-paralyzable: tau", ta * 1e6, ".3f", "us")
    rep.kv("paralyzable: n0", n0b, ".1f", "1/s")
    rep.kv("paralyzable: tau", tb * 1e6, ".3f", "us")
    rows = []
    chi_a = chi_b = 0.0
    for t, mm, s in zip(ts, m, sig):
        n = math.exp(-lam * t)
        pa = model.nonpar_obs(n0a * n, ta)
        pb = model.par_obs(n0b * n, tb)
        ra, rb = (mm - pa) / s, (mm - pb) / s
        chi_a += ra * ra
        chi_b += rb * rb
        rows.append([t, mm, ra, rb])
    rep.line("Residuals in units of the Poisson standard deviation")
    rep.table(["t s", "m 1/s", "res nonpar", "res par"], rows,
              [".0f", ".1f", "+.2f", "+.2f"])
    rep.kv("chi-square, non-paralyzable", chi_a, ".2f")
    rep.kv("chi-square, paralyzable", chi_b, ".2f")
    rep.kv("degrees of freedom (7 points, 2 parameters)", 5, "d")
    rep.line()
    mobs = 6.0e4
    rep.line(f"Correcting an observed rate m = {mobs:.0f} 1/s")
    na = model.nonpar_true(mobs, ta)
    nb = model.par_true_low(mobs, tb)
    rep.kv("non-paralyzable fit: n", na, ".1f", "1/s")
    rep.kv("paralyzable fit: n (low branch)", nb, ".1f", "1/s")
    rep.kv("difference between the models", (nb / na - 1) * 100, ".2f", "%")
    # high branch of the paralyzable model by bisection on x e^{-x} = m tau
    target = mobs * tb
    lo, hi = 1.0, 30.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid * math.exp(-mid) > target:
            lo = mid
        else:
            hi = mid
    rep.kv("paralyzable: high-branch n", lo / tb, ".4g", "1/s")
    rep.kv("max observable rate 1/(e tau), par", 1 / (math.e * tb), ".1f", "1/s")
    rep.kv("ceiling 1/tau, non-paralyzable", 1 / ta, ".1f", "1/s")
    rep.kv("true rate used to build the record", rec["decay_n0_cps"], ".1f", "1/s")
    save(rep, "we4_deadtime")


if __name__ == "__main__":
    main()
