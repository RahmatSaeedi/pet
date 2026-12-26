"""Lesson sec-ch18-d-limits: decision threshold L_C and detection limit L_D
(Currie 1968; eq-ch18-lc, eq-ch18-ld), with a Monte Carlo check of the two
error rates.

    python companion/ch18/l_limits.py
"""
import math

import numpy as np

from common import Report, gamma_line, model, save, t18


def main() -> None:
    rep = Report()
    cs = t18("counting_stats")
    b = cs["bkg_counts_currie"]
    ka, kb = cs["k_alpha"], cs["k_beta"]
    rep.line(f"Background B = {b:.0f} counts expected in the gross time;")
    rep.line(f"one-sided quantiles k_alpha = k_beta = {ka}")
    rows = []
    for name, tr in (("paired, t_b = t_g", 1.0), ("t_b = 4 t_g", 0.25),
                     ("background known", 0.0)):
        s0 = math.sqrt(b * (1 + tr))
        lc, ld = model.currie_limits(b, tr, ka, kb)
        rows.append([name, s0, lc, ld, ld / lc])
    rep.table(["case", "sigma0", "L_C", "L_D", "L_D/L_C"], rows,
              ["s", ".2f", ".2f", ".2f", ".3f"])
    rep.line()
    # Monte Carlo: paired case, false-positive and false-negative rates
    lc, ld = model.currie_limits(b, 1.0, ka, kb)
    rng = np.random.default_rng(1805)
    n = 400000
    bg = rng.poisson(b, n)          # background in the gross measurement
    bb = rng.poisson(b, n)          # separate background measurement
    net0 = bg - bb
    gross_d = rng.poisson(b + ld, n)
    net_d = gross_d - rng.poisson(b, n)
    rep.line(f"Monte Carlo, paired case, {n} trials")
    rep.kv("P(net > L_C | no signal)", float(np.mean(net0 > lc)), ".4f")
    rep.kv("P(net <= L_C | signal = L_D)", float(np.mean(net_d <= lc)), ".4f")
    rep.kv("nominal alpha = beta", 0.05, ".4f")
    rep.line()
    # detection limit as an activity of Au-198 for the foil counting set-up
    g = t18("gold_foils")
    i_g, _ = gamma_line("Au-198", 411.8)
    tc = g["t_c_s"] * g["live_fraction"]
    a_d = ld / (g["eps_peak_412"] * i_g * tc)
    rep.line("Detection limit as an Au-198 activity (eps, I_gamma, live time)")
    rep.kv("eps x I_gamma x t_live", g["eps_peak_412"] * i_g * tc, ".3f", "s")
    rep.kv("A_D = L_D / (eps I_g t_live)", a_d, ".3f", "Bq")
    save(rep, "l_limits")


if __name__ == "__main__":
    main()
