"""Lesson d-gr: fit log N = a - b M to a catalogue and say how well.

The catalogue is synthetic (A-820). Three estimators of b are compared on the one
catalogue and on 2000 repeated catalogues: the Aki-Utsu maximum likelihood, the
least-squares line through the cumulative counts (the textbook plot), and the
non-parametric bootstrap for the standard error.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report

CAT = c.CAT


# [start: aki]
def aki_utsu(mags, mc, dm):
    """Maximum-likelihood b of an exponential magnitude law, bin width dm."""
    return math.log10(math.e) / (np.mean(mags) - (mc - dm / 2.0))


def aki_se(b, n):
    return b / math.sqrt(n)
# [end: aki]


def one_catalogue(rng, mmax=None):
    mmax = CAT["mmax_true"] if mmax is None else mmax
    n = int(rng.poisson(CAT["nu_true"] * CAT["years"]))
    mg = m.gr_sample(rng, n, CAT["b_true"], CAT["mc"] - CAT["dm"] / 2, mmax)
    mg = np.round(mg / CAT["dm"]) * CAT["dm"]
    return mg[mg >= CAT["mc"] - 1e-9]


def main():
    r = Report()
    mags = c.catalogue()
    n, yrs, mc, dm = len(mags), CAT["years"], CAT["mc"], CAT["dm"]
    r.line(f"catalogue: {n} events with M >= {mc} in {yrs:.0f} a (synthetic, seed {CAT['seed']})")
    r.line(f"largest magnitude in the catalogue: {mags.max():.1f}")
    r.line()
    edges = np.arange(mc, mags.max() + 1e-9, 0.5)
    rows = []
    for e in edges:
        k = int((mags >= e - 1e-9).sum())
        rows.append([e, k, k / yrs, math.log10(k / yrs) if k else float("nan")])
    r.table(["M", "N(>=M)", "rate [1/a]", "log10 rate"], rows, [".1f", "d", ".4f", ".3f"])
    r.line()
    b_ml = aki_utsu(mags, mc, dm)
    se_ml = aki_se(b_ml, n)
    b_ls, icpt = m.b_least_squares_cumulative(mags, mc, dm)
    rng = np.random.default_rng(CAT["seed"] + 1)
    bs = [aki_utsu(rng.choice(mags, n), mc, dm) for _ in range(4000)]
    r.line(f"b (Aki-Utsu ML)        = {b_ml:.4f}   se = b/sqrt(n) = {se_ml:.4f}")
    r.line(f"b (bootstrap, 4000)    = {np.mean(bs):.4f}   se = {np.std(bs, ddof=1):.4f}")
    r.line(f"b (least squares cum.) = {b_ls:.4f}")
    r.line(f"true b                 = {CAT['b_true']:.4f}")
    r.line(f"(b_ML - true)/se       = {(b_ml - CAT['b_true']) / se_ml:+.2f}")
    nu_c = n / yrs
    a_val = math.log10(nu_c) + b_ml * mc
    r.line(f"nu(M>={mc}) = {nu_c:.4f} /a, relative se 1/sqrt(n) = {1 / math.sqrt(n):.4f}")
    r.line(f"a = log10 nu + b mc    = {a_val:.4f}   (log N = a - b M, rate per year)")
    r.line()
    r.line("extrapolated rate nu(>=M) and its relative standard error")
    r.line("  ln nu(M) = ln nu_c - beta (M - mc);  rel var = 1/n + ((M-mc) beta)^2 / n")
    beta = m.beta_of_b(b_ml)
    rows = []
    for mm in (5.5, 6.0, 6.5, 7.0, 7.5):
        nu = nu_c * math.exp(-beta * (mm - mc))
        rel = math.sqrt(1 / n + (beta * (mm - mc)) ** 2 / n)
        bt = m.beta_of_b(CAT["b_true"])
        dd = CAT["mmax_true"] - mc + dm / 2
        nu_true = CAT["nu_true"] * (math.exp(-bt * (mm - mc)) - math.exp(-bt * dd)) / (1 - math.exp(-bt * dd))
        rows.append([mm, nu, rel, 1 / nu, nu_true])
    r.table(["M", "nu fit [1/a]", "rel se", "T fit [a]", "nu true"], rows, [".1f", ".5f", ".3f", ".0f", ".5f"])
    b_tr = m.b_mle_truncated(mags, mc - dm / 2, CAT["mmax_true"])
    r.line(f"b (truncated ML, Mmax={CAT['mmax_true']} given) = {b_tr:.4f}")
    c.publish(gr_b_tr=b_tr, gr_n=n, gr_b_ml=b_ml, gr_b_se=se_ml, gr_b_ls=b_ls, gr_b_boot_se=float(np.std(bs, ddof=1)),
              gr_nu_c=nu_c, gr_a=a_val)
    r.line()
    # repeated catalogues
    rng = np.random.default_rng(777)
    reps = 2000
    bm, bl, ses, bt_ = [], [], [], []
    for _ in range(reps):
        mg = one_catalogue(rng)
        if len(mg) < 20:
            continue
        b1 = aki_utsu(mg, mc, dm)
        bm.append(b1)
        ses.append(aki_se(b1, len(mg)))
        bl.append(m.b_least_squares_cumulative(mg, mc, dm)[0])
        bt_.append(m.b_mle_truncated(mg, mc - dm / 2, CAT["mmax_true"]))
    bm, bl, ses, bt_ = np.array(bm), np.array(bl), np.array(ses), np.array(bt_)
    k = len(bm)
    r.line(f"{k} repeated {yrs:.0f}-a catalogues from the same truth (b = {CAT['b_true']})")
    r.table(["estimator", "mean b", "sd of b", "bias", "se of mean"],
            [["Aki-Utsu ML", bm.mean(), bm.std(ddof=1), bm.mean() - CAT["b_true"], bm.std(ddof=1) / math.sqrt(k)],
             ["truncated ML", bt_.mean(), bt_.std(ddof=1), bt_.mean() - CAT["b_true"], bt_.std(ddof=1) / math.sqrt(k)],
             ["least squares", bl.mean(), bl.std(ddof=1), bl.mean() - CAT["b_true"], bl.std(ddof=1) / math.sqrt(k)]],
            ["s", ".4f", ".4f", "+.4f", ".4f"])
    # split the Aki-Utsu bias into its parts. Same generator, three steps: (1) law NOT truncated and magnitudes NOT
    # binned: only the estimator's own small-sample bias n/(n-1) is left; (2) add the 0.1 binning; (3) add truncation.
    rng_u = np.random.default_rng(778)
    reps_u = 20000      # ten times the truncated run: the parts are ~0.004-0.012 against se 0.0018 at 2000
    bu, bn, nu_ = [], [], []
    for _ in range(reps_u):
        n_ = int(rng_u.poisson(CAT["nu_true"] * yrs))
        raw = m.gr_sample(rng_u, n_, CAT["b_true"], mc - dm / 2, math.inf)
        bu.append(math.log10(math.e) / (raw.mean() - (mc - dm / 2)))
        nu_.append(n_)
        mg = np.round(raw / dm) * dm
        mg = mg[mg >= mc - 1e-9]
        bn.append(aki_utsu(mg, mc, dm))
    bu, bn, nu_ = np.array(bu), np.array(bn), np.array(nu_)
    pred = float(np.mean(CAT["b_true"] * nu_ / (nu_ - 1.0)))
    se_u = float(bu.std(ddof=1) / math.sqrt(len(bu)))
    r.line(f"bias of Aki-Utsu b, {reps_u} catalogues each, mean n = {nu_.mean():.1f}, se of each mean {se_u:.4f}:")
    r.line(f"  untruncated law, unbinned magnitudes: {bu.mean() - CAT['b_true']:+.4f}   "
           f"(prediction b n/(n-1) = {pred - CAT['b_true']:+.4f})")
    r.line(f"  untruncated law, binned at {dm}:        {bn.mean() - CAT['b_true']:+.4f}   -> binning {bn.mean() - bu.mean():+.4f}")
    r.line(f"  truncated law (as the table, 2000):  {bm.mean() - CAT['b_true']:+.4f}   -> truncation {bm.mean() - bn.mean():+.4f} (se 0.0018)")
    c.publish(gr_unb_bias=float(bu.mean() - CAT["b_true"]), gr_unb_se=se_u, gr_nn1_pred=pred - CAT["b_true"],
              gr_bin_bias=float(bn.mean() - bu.mean()), gr_trunc_part=float(bm.mean() - bn.mean()))
    cover = float(np.mean(np.abs(bm - CAT["b_true"]) < ses))
    r.line(f"mean of the formula se over the repeats = {ses.mean():.4f}")
    r.line(f"sd of the ML b over the repeats       = {bm.std(ddof=1):.4f}")
    r.line(f"fraction of repeats with |b_ML - b_true| < se = {cover:.3f}  (normal: 0.683)")
    c.publish(gr_rep_k=k, gr_rep_ml_mean=float(bm.mean()), gr_rep_ml_sd=float(bm.std(ddof=1)),
              gr_rep_tr_mean=float(bt_.mean()), gr_rep_tr_sd=float(bt_.std(ddof=1)), gr_rep_ls_mean=float(bl.mean()), gr_rep_ls_sd=float(bl.std(ddof=1)),
              gr_rep_se_mean=float(ses.mean()), gr_rep_cover=cover)
    write_csv(c.csv("gr"), ["M", "logN"], [[e, math.log10((mags >= e - 1e-9).sum() / yrs)] for e in np.arange(mc, mags.max() + 1e-9, dm)
                                           if (mags >= e - 1e-9).sum() > 0])
    r.save(c.out("l_gr"))


if __name__ == "__main__":
    main()
