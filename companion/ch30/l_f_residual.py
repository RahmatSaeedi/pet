"""Lesson sec-ch30-f-residual: weighted residuals, chi-square, the runs
test and what a long-lived impurity does to a half-life fit.

    python companion/ch30/l_f_residual.py
"""
import math

import numpy as np

import common as c
import lib_f as f
import model as m
from common import Report, write_csv


def summarise(rep: Report, name: str, tm, cts, t_true_min):
    th, uth, lam, ul, chi2, dof, res = f.fit_half_life(tm, cts)
    npos, nneg = f.sign_counts(res)
    mu, sd = m.expected_runs(npos, nneg)
    nr = m.runs(res)
    rep.line(name)
    rep.kv("T1/2 +- u", th / 60, ".2f", f"+- {uth / 60:.2f} min")
    rep.kv("bias vs true (base true T1/2)", (th / 60 / t_true_min - 1) * 100,
           ".2f", "%")
    rep.kv("chi2 ; nu", chi2, ".2f", f"; {dof}")
    rep.kv("chi2/nu (expect 1 +- sqrt(2/nu))", chi2 / dof, ".2f",
           f"+- {math.sqrt(2 / dof):.2f}")
    rep.kv("p-value", f.chi2_pvalue(chi2, dof), ".4f")
    rep.kv("signs + / -", npos, "d", f"/ {nneg}")
    rep.kv("runs ; expected", nr, "d", f"; {mu:.1f} +- {sd:.1f}")
    rep.kv("runs z", (nr - mu) / sd, ".2f")
    return th, uth, lam, chi2, dof, res


def main() -> None:
    rep = Report()
    r = c.t30("halflife_record")
    lam_t = c.lam_s("Ga-68")
    delta, nint, r0 = r["interval_s"], r["n_intervals"], r["rate0_cps"]
    t_true = m.LN2 / lam_t / 60.0
    tm = f.midpoints(delta, nint)
    frac = r["impurity_fraction"]
    # A: clean (same record as the previous lesson)
    ca = np.random.default_rng(r["seed"]).poisson(
        f.interval_counts(r0, lam_t, delta, nint)).astype(float)
    ra = summarise(rep, "A. clean record (20 cps, seed of the register)", tm, ca, t_true)[-1]
    rep.line()
    # B: register impurity 0.002 of the initial rate
    cb = np.random.default_rng(r["seed"]).poisson(
        f.interval_counts(r0, lam_t, delta, nint, frac * r0)).astype(float)
    summarise(rep, "B. impurity 0.002 x R0, same statistics", tm, cb, t_true)
    rep.line()
    # C: stronger impurity and more counts (teaching)
    r0c, fc = 2000.0, 0.01
    cc = np.random.default_rng(r["seed"] + 1).poisson(
        f.interval_counts(r0c, lam_t, delta, nint, fc * r0c)).astype(float)
    th, uth, lam, chi2, dof, rc = summarise(
        rep, "C. impurity 0.01 x R0, R0 = 2000 cps", tm, cc, t_true)
    rep.line()
    rep.line("C: weighted residuals r_i = (ln N - fit) sqrt(N)")
    rep.table(["i", "t min", "N", "r_A", "r_C"],
              [[i + 1, tm[i] / 60, cc[i], ra[i], rc[i]] for i in range(nint)],
              ["d", ".0f", ".0f", ".2f", ".2f"])
    rep.line()
    # fix 1: two-component fit
    a, l2, c0, cov, chi2b = m.fit_exp_plus_const(tm, cc, lam_t * 0.9)
    t2, ut2 = m.half_life_from_lambda(l2, math.sqrt(cov[1, 1]))
    rep.line("Fix 1: N = a exp(-lam t) + c (Poisson weights from the model)")
    rep.kv("T1/2 +- u", t2 / 60, ".2f", f"+- {ut2 / 60:.2f} min")
    rep.kv("bias vs true", (t2 / 60 / t_true - 1) * 100, ".2f", "%")
    rep.kv("chi2 ; nu", chi2b, ".2f", f"; {nint - 3}")
    rep.kv("impurity rate c/delta", c0 / delta, ".3f", f"+- {math.sqrt(cov[2, 2]) / delta:.3f} cps")
    rep.kv("true impurity rate", fc * r0c, ".3f", "cps")
    rep.kv("impurity share of N(0)", c0 / (a + c0) * 100, ".2f", "%")
    rep.line()
    # fix 2: scale u
    rep.line("Fix 2 (a patch): u scaled by sqrt(chi2/nu)")
    sc = math.sqrt(chi2 / dof)
    rep.kv("scale factor", sc, ".2f")
    rep.kv("u(T1/2) before ; after", uth / 60, ".3f", f"; {uth / 60 * sc:.3f} min")
    z0 = abs(th / 60 - t_true) / (uth / 60)
    rep.kv("|T - T_true| / u before ; after", z0, ".1f", f"; {z0 / sc:.1f}")
    rep.line()
    # window: first n intervals only
    rep.line("Window: fit only the first intervals of record C")
    rows = []
    for nn in (18, 13, 10, 7):
        th2, u2, _, _, ch2, d2, _ = f.fit_half_life(tm[:nn], cc[:nn])
        rows.append([nn, nn * delta / (t_true * 60), th2 / 60,
                     (th2 / 60 / t_true - 1) * 100, u2 / 60, ch2 / d2,
                     f.chi2_pvalue(ch2, d2)])
    rep.table(["n", "T/T1/2", "T1/2", "bias %", "u", "chi2/nu", "p"], rows,
              ["d", ".2f", ".2f", ".2f", ".3f", ".2f", ".3f"])
    rep.save("companion/ch30/expected/l_f_residual.txt")
    write_csv("diagrams/data/ch30-residuals.csv", ["t", "rA", "rB", "rC"],
              [[float(tm[i] / 60), float(ra[i]),
                float(f.fit_half_life(tm, cb)[-1][i]), float(rc[i])]
               for i in range(nint)])


if __name__ == "__main__":
    main()
