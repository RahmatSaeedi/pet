"""Lessons on conservative and best-estimate analysis: l_wilks (the sample
sizes of order statistics and the coverage they give) and l_bepu (a
best-estimate-plus-uncertainty run of the 1.50 $ in 0.5 s ramp: nominal,
conservative bounding, the 95/95 value from 59 runs, and the empirical
95th percentile from the full sample, with standard errors and run counts).
Inputs: A-725 (independent uniform distributions, teaching values)."""
from __future__ import annotations

import math
from math import comb

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

m = c.own


def one(rng_row):
    sf, sc, dl, sh, wo = rng_row
    res = s.ria(1.5, 0.5, 1.2, scale_f=sf, scale_c=sc, delay=dl, scale_h=sh,
                worth=wo * c.dollar())
    i = int(res.P.argmax())
    return float(res.P[i]) / 1e6, float(res.E[i]) / 1e6


def main():
    # ------------------------------------------------------- BEPU sample
    cfg = data.reg("ch37.bepu_inputs")
    N = int(cfg["n_runs"])
    rng = np.random.default_rng(int(cfg["seed"]))
    lo_c, hi_c = cfg["coefficient_scale_range"]
    lo_d, hi_d = cfg["trip_delay_range_s"]
    lo_h, hi_h = cfg["film_scale_range"]
    lo_w, hi_w = cfg["scram_worth_range_dollar"]
    X = np.column_stack([rng.uniform(lo_c, hi_c, N), rng.uniform(lo_c, hi_c, N),
                         rng.uniform(lo_d, hi_d, N), rng.uniform(lo_h, hi_h, N),
                         rng.uniform(lo_w, hi_w, N)])
    out = np.array([one(row) for row in X])
    P = out[:, 0]
    nom = one((1.0, 1.0, 0.025, 1.0, 10.0))
    cons = one((lo_c, lo_c, hi_d, lo_h, lo_w))
    r = Report()
    r.line(f"BEPU sample of the 1.50 $ in 0.5 s ramp: {N} runs, seed "
           f"{int(cfg['seed'])}")
    r.line("inputs: Doppler and coolant coefficient scales U(0.7, 1.3), trip")
    r.line("delay U(12.5, 50) ms, film scale U(0.8, 1.2), shutdown worth")
    r.line("U(8, 10) $; output: peak power MW")
    q95, se95 = m.percentile_ci(P, 0.95)
    q50, se50 = m.percentile_ci(P, 0.50)
    r.kv("nominal inputs", nom[0], ".1f", "MW")
    r.kv("benchmark (ANL)", data.reg("hrr_kin12.anl_fast_leu_150")["p_peak_MW"],
         ".1f", "MW")
    r.kv("sample median", f"{q50:.1f} +- {se50:.1f} MW (bootstrap se, n={N})")
    r.kv("sample 95th percentile", f"{q95:.1f} +- {se95:.1f} MW (bootstrap se)")
    r.kv("sample maximum", P.max(), ".1f", "MW")
    r.kv("sample minimum", P.min(), ".1f", "MW")
    r.kv("conservative bound (every input at its adverse end)", cons[0], ".1f",
         "MW")
    # Wilks: maximum of the first 59 runs, then many random 59-subsets
    n59 = m.wilks_first_order(0.95, 0.95)
    r.kv("Wilks n for 95/95, first order", n59)
    r.kv("maximum of the first 59 runs", P[:n59].max(), ".1f", "MW")
    rng2 = np.random.default_rng(7)
    trials = 4000
    mx = np.array([P[rng2.choice(N, n59, replace=False)].max()
                   for _ in range(trials)])
    cover = float(np.mean(mx >= q95))
    se_cover = math.sqrt(cover * (1 - cover) / trials)
    r.kv("max-of-59 >= sample 95th pct",
         f"{cover:.4f} +- {se_cover:.4f} ({trials} subsets of {N})")
    k_above = int(np.sum(P >= q95))
    exact = 1.0 - comb(N - k_above, n59) / comb(N, n59)
    r.kv("exact expectation (hypergeometric)",
         f"{exact:.4f} (k = {k_above} of {N} runs above)")
    r.kv("subset coverage minus exact",
         f"{(cover - exact) / se_cover:+.2f} standard errors")
    r.kv("mean of max-of-59", mx.mean(), ".1f", "MW")
    r.kv("spread of max-of-59 (1 sd)", mx.std(ddof=1), ".1f", "MW")
    r.line()
    r.line(f"Which inputs drive the peak (rank correlation, n = {N} runs)")
    names = ["Doppler scale", "coolant scale", "trip delay", "film scale",
             "shutdown worth"]
    rows = []
    for j, nme in enumerate(names):
        rx = np.argsort(np.argsort(X[:, j]))
        ry = np.argsort(np.argsort(P))
        rho = float(np.corrcoef(rx, ry)[0, 1])
        rows.append([nme, rho])
    r.table(["input", "Spearman rho"], rows, ["", ".3f"])
    r.save(c.out("l_bepu"))
    write_csv("diagrams/data/ch37-bepu.csv", ["peak_MW"],
              [[x] for x in np.sort(P)])


if __name__ == "__main__":
    main()
