"""WE 2-9 (M): reading a NEMA-style decay series -- synthetic measured count
rates of HS-1 (Poisson counts, delayed-window randoms), linear fits of
ln(T/a) and ln(R/a^2) against a, and the fitted NECR peak with its spread.

The data are SYNTHETIC (generated here from the teaching model, A-020).
"""
from __future__ import annotations

import math

import numpy as np

import inputs
import model
from inputs import data, T_HALF_F18 as TH
from homayoun.report import Report, write_csv


def series(sc, rng):
    """One synthetic decay series: concentrations and measured T, R, NECR."""
    a0, hours, frame, _ = data.reg("hs1.decay_series")
    times = np.arange(0.0, hours * 60.0 + 1e-9, TH / 4.0)          # min
    a = a0 * np.exp(-math.log(2) / TH * times)
    t, s, r, _, _ = model.count_rates(a, sc)
    p = rng.poisson((t + s + r) * frame) / frame                   # prompts
    d = rng.poisson(r * frame) / frame                             # delayed
    t_m = (p - d) * (1.0 - sc.sf)                                  # SF known
    return a, t_m, d, p


def fit(a, t_m, r_m):
    """alpha, gamma from ln(T/a) = ln alpha - gamma a; beta from
    ln(R/a^2) = ln beta - gamma a (least squares, both lines)."""
    g1, la = np.polyfit(a, np.log(t_m / a), 1)
    ok = r_m > 0
    g2, lb = np.polyfit(a[ok], np.log(r_m[ok] / a[ok] ** 2), 1)
    return math.exp(la), -g1, math.exp(lb), -g2


# [start: solve]
def solve():
    sc = inputs.scanner_hs1()
    n_rep = data.reg("hs1.decay_series")[3]
    rng = np.random.default_rng(7)
    a, t_m, r_m, p = series(sc, rng)
    alpha, gam, beta, gam_r = fit(a, t_m, r_m)
    sc_fit = model.Scanner(alpha, sc.sf, gam / (2 * sc.dead_s),
                           sc.pair_frac, sc.window_s, sc.dead_s)
    # beta fitted directly: rescale the pair fraction to reproduce it
    beta_unit = 0.5 * sc.window_s * sc_fit.singles ** 2
    sc_fit = model.Scanner(alpha, sc.sf, sc_fit.singles, beta / beta_unit,
                           sc.window_s, sc.dead_s)
    peak_true = model.necr_peak(sc, 1.0)
    peak_fit = model.necr_peak(sc_fit, 1.0)
    reps = []
    for _ in range(n_rep):
        a2, t2, r2, _ = series(sc, rng)
        al, ga, be, _ = fit(a2, t2, r2)
        s2 = model.Scanner(al, sc.sf, ga / (2 * sc.dead_s), sc.pair_frac,
                           sc.window_s, sc.dead_s)
        bu = 0.5 * sc.window_s * s2.singles ** 2
        s2 = model.Scanner(al, sc.sf, s2.singles, be / bu, sc.window_s,
                           sc.dead_s)
        reps.append(model.necr_peak(s2, 1.0))
    # a dose calibrator reading high by its 1-sigma uncertainty (A-027)
    cal = 1.0 + data.reg("suv_budget.components")["dose_calibrator"]
    al, ga, be, _ = fit(cal * a, t_m, r_m)
    s3 = model.Scanner(al, sc.sf, ga / (2 * sc.dead_s), sc.pair_frac,
                       sc.window_s, sc.dead_s)
    s3 = model.Scanner(al, sc.sf, s3.singles,
                       be / (0.5 * sc.window_s * s3.singles ** 2),
                       sc.window_s, sc.dead_s)
    peak_cal = model.necr_peak(s3, 1.0)
    return sc, a, t_m, r_m, p, (alpha, gam, beta, gam_r), peak_true, \
        peak_fit, np.percentile(reps, [5, 50, 95]), (cal, peak_cal)
# [end: solve]


def main():
    sc, a, t_m, r_m, p, prm, pk_t, pk_f, pct, (cal, pk_c) = solve()
    alpha, gam, beta, gam_r = prm
    gam_true = 2 * sc.dead_s * sc.singles
    beta_true = 0.5 * sc.window_s * sc.pair_frac * sc.singles ** 2
    r = Report()
    r.kv("frames in the series", len(a), "d")
    r.kv("concentration range", f"{a[-1]:.3f} to {a[0]:.0f}", unit="kBq/mL")
    r.line()
    r.table(["parameter", "true", "fitted"],
            [["c_T kcps/(kBq/mL)", sc.trues / 1e3, alpha / 1e3],
             ["kappa 1/(kBq/mL), T fit", gam_true, gam],
             ["kappa 1/(kBq/mL), R fit", gam_true, gam_r],
             ["c_R cps/(kBq/mL)^2", beta_true, beta]],
            ["s", ".4g", ".4g"])
    r.line("(c_T, kappa, c_R are alpha, gamma, beta in the code)")
    y0, y1 = math.log(t_m[0] / a[0]), math.log(t_m[-1] / a[-1])
    r.kv("first frame: a, ln(T/a)", f"{a[0]:.3f}, {y0:.4f}")
    r.kv("last frame: a, ln(T/a)", f"{a[-1]:.3f}, {y1:.4f}")
    slope = (y0 - y1) / (a[0] - a[-1])
    r.kv("two-frame slope -> kappa", -slope, ".4f")
    r.kv("two-frame intercept -> c_T", math.exp(y1 - slope * a[-1]) / 1e3,
         ".2f", "kcps/(kBq/mL)")
    r.line()
    r.kv("NECR peak, true model", pk_t, ".2f", "kBq/mL")
    r.kv("NECR peak, fitted (this series)", pk_f, ".2f", "kBq/mL")
    r.kv("fitted peak P5 / P50 / P95",
         f"{pct[0]:.2f} / {pct[1]:.2f} / {pct[2]:.2f}", unit="kBq/mL")
    r.kv(f"fitted peak, calibrator x {cal:.2f}", pk_c, ".2f", "kBq/mL")
    r.kv("shift of the reported peak", 100 * (pk_c / pk_f - 1), ".1f", "%")
    r.save("companion/ch02/expected/we9_fit.txt")

    n_m = t_m ** 2 / (p) / 1e3                 # measured NECR (k = 1 form)
    write_csv("diagrams/data/ch02-necr-meas.csv", ["a", "n"],
              [[x, y] for x, y in zip(a, n_m) if x >= 0.5])


if __name__ == "__main__":
    main()
