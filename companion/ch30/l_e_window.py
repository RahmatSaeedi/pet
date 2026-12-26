"""Lesson sec-ch30-e-mda: how the window width trades signal for background
(Lu-177m line, 3600 s), and the two terms of A_D against counting time.

    python companion/ch30/l_e_window.py
"""
import math

import calib as k
import common as c
from common import Report, model, save


def main() -> None:
    li = c.t30("limits_inputs")
    lp = c.t30("limits_products")
    fit = k.fit_efficiency(k.calibration_record())
    e, i, t = 378.5036, 0.294, li["count_s"]["Lu-177m"]
    eps, _ = k.eps_fit(fit, e)
    fw = k.fwhm_hpge(e)
    rep = Report()
    rep.line(f"Lu-177m 378.50 keV, FWHM {fw:.3f} keV, t = {t:.0f} s")
    rows = []
    best = None
    # [start: win]
    for fwin in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0):
        frac = math.erf(fwin * math.sqrt(math.log(2.0)))
        b = model.background_counts(k.background_rate, e, fw, fwin, t)
        s0, lc, ld = model.currie(b, lp["sideband_ratio"],
                                  li["k_alpha"], li["k_beta"])
        a_d = model.activity_limit(ld, eps * frac, i, t)
        rows.append([fwin, frac, b, ld, a_d])
        if best is None or a_d < best[1]:
            best = (fwin, a_d)
    # [end: win]
    rep.table(["window/FWHM", "area frac", "B", "L_D", "A_D Bq"], rows,
              [".2f", ".5f", ".2f", ".2f", ".4f"])
    rep.kv("best window in the table", best[0], ".2f", "FWHM")
    rep.line()
    # two terms of A_D: k^2/(eps I t) and 2 k sigma0/(eps I t)
    k_ = li["k_alpha"]
    rate = model.background_counts(k.background_rate, e, fw, li["window_fwhm_factor"], 1.0)
    rep.line("A_D = k^2/(eps I t) + 2 k sigma0/(eps I t), sigma0 = sqrt(1.5 rate t)")
    rows = []
    for tt in (10.0, 100.0, 900.0, 3600.0, 14400.0, 86400.0):
        s0 = math.sqrt(rate * tt * (1.0 + lp["sideband_ratio"]))
        t1 = k_ * k_ / (eps * i * tt)
        t2 = 2.0 * k_ * s0 / (eps * i * tt)
        rows.append([tt, t1, t2, t1 + t2, t2 / (t1 + t2)])
    rep.table(["t s", "k2 term", "sigma term", "A_D Bq", "sigma share"], rows,
              [".0f", ".4f", ".4f", ".4f", ".4f"])
    rep.line("(this time table is the window-complete model: area fraction 1)")
    t_star = k_ * k_ / (4.0 * rate * (1.0 + lp["sideband_ratio"]))
    rep.kv("crossover time t* = k^2/(4 rate (1+rho))", t_star, ".1f", "s")
    # ---- two named definitions of A_D, the cost of the 2.5 FWHM window, flatness
    w0 = li["window_fwhm_factor"]

    def a_d_w(w, tt, with_frac):
        frac = math.erf(w * math.sqrt(math.log(2.0))) if with_frac else 1.0
        b = model.background_counts(k.background_rate, e, fw, w, tt)
        _, _, ld = model.currie(b, lp["sideband_ratio"], li["k_alpha"], li["k_beta"])
        return model.activity_limit(ld, eps * frac, i, tt)

    rep.line()
    rep.line("Two definitions of A_D at the register window (3600 s)")
    rep.kv("A_D(w) window-complete (no area fraction, published)", a_d_w(w0, t, False), ".4f", "Bq")
    rep.kv("A_D(f) with area fraction erf(w sqrt(ln2))", a_d_w(w0, t, True), ".4f", "Bq")
    rep.kv("difference on the window-complete base",
           (a_d_w(w0, t, True) / a_d_w(w0, t, False) - 1) * 100, ".3f", "%")
    ws = [0.5 + 0.01 * j for j in range(0, 351)]
    vals = [a_d_w(w, t, True) for w in ws]
    jm = min(range(len(ws)), key=lambda j: vals[j])
    wb, amin = ws[jm], vals[jm]
    rep.line()
    rep.kv("optimum window (fine grid, with fraction)", wb, ".2f", "FWHM")
    rep.kv("A_D at the optimum", amin, ".4f", "Bq")
    rep.kv("A_D(2.5 FWHM) above the optimum",
           (a_d_w(w0, t, True) / amin - 1) * 100, ".1f", "% of the optimum")
    inside = [w for w, v in zip(ws, vals) if v <= 1.01 * amin]
    rep.kv("within 1 % of the optimum: from", min(inside), ".2f", "FWHM")
    rep.kv("within 1 % of the optimum: to", max(inside), ".2f", "FWHM")
    # counting time to reach 1.5 Bq, with fraction
    def t_for(w, target, with_frac):
        lo, hi = 10.0, 1.0e7
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if a_d_w(w, mid, with_frac) > target:
                lo = mid
            else:
                hi = mid
        return hi
    rep.line()
    for w in (1.25, w0):
        rep.kv(f"time for A_D = 1.5 Bq, w = {w}, with fraction", t_for(w, 1.5, True), ".0f", "s")
    rep.kv("time for A_D = 1.5 Bq, w = 2.5, window-complete", t_for(w0, 1.5, False), ".0f", "s")
    save(rep, "l_e_window")


if __name__ == "__main__":
    main()
