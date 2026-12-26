"""Lesson sec-ch18-g-correlation: shared inputs cancel in the Cd ratio and
are amplified in the bare - Cd difference (eq-ch18-cov, eq-ch18-ratio);
Monte Carlo propagation (JCGM 101) as a check.

    python companion/ch18/l_correlation.py
"""
import math

import numpy as np

from common import Report, save, t18
import lib_dg


def main() -> None:
    rep = Report()
    rec, val, unc, kind = lib_dg.nominal()

    def f(x):
        return lib_dg.pair_model(x, rec)

    nom = f(val)
    # each foil rate alone
    _, u_b, _ = lib_dg.gum(f, val, unc, "r_bare")
    _, u_c, _ = lib_dg.gum(f, val, unc, "r_cd")
    ub, uc = u_b / nom["r_bare"], u_c / nom["r_cd"]
    rep.line("Relative uncertainty of each foil rate (all inputs)")
    rep.kv("bare foil u_rel", ub * 100, ".3f", "%")
    rep.kv("Cd-covered foil u_rel", uc * 100, ".3f", "%")
    # correlation of the two rates from the shared inputs
    cov = 0.0
    _, _, rb_rows = lib_dg.gum(f, val, unc, "r_bare")
    _, _, rc_rows = lib_dg.gum(f, val, unc, "r_cd")
    for (k, _, cb), (_, _, cc) in zip(rb_rows, rc_rows):
        cov += cb * cc
    rho = cov / (u_b * u_c)
    rep.kv("covariance-based correlation rho", rho, ".4f")
    rep.line()
    rep.line("Cd ratio R_Cd = r_bare / r_cd")
    _, u_r, _ = lib_dg.gum(f, val, unc, "R_Cd")
    rep.kv("R_Cd", nom["R_Cd"], ".5f")
    rep.kv("u_rel, GUM with correlation", u_r / nom["R_Cd"] * 100, ".3f", "%")
    rep.kv("u_rel, eq-ch18-ratio with rho", 100 * math.sqrt(ub**2 + uc**2 - 2 * rho * ub * uc),
           ".3f", "%")
    rep.kv("u_rel if wrongly independent", math.sqrt(ub**2 + uc**2) * 100, ".3f", "%")
    rep.line()
    rep.line("Thermal flux from the difference r_bare - r_cd (F_Cd = G_th = 1)")
    _, u_p, rows = lib_dg.gum(f, val, unc, "phi_th")
    amp = nom["r_bare"] / (nom["r_bare"] - nom["r_cd"])
    rep.kv("phi_th", nom["phi_th"], ".4e", "1/(cm2 s)")
    rep.kv("amplification r_bare/(r_bare-r_cd)", amp, ".3f")
    rep.kv("u_rel phi_th, GUM", u_p / nom["phi_th"] * 100, ".3f", "%")
    eps_c = [abs(cu) for k, _, cu in rows if k == "eps"][0] / nom["phi_th"]
    mb_c = [abs(cu) for k, _, cu in rows if k == "m_bare"][0] / nom["phi_th"]
    rep.kv("contribution of eps (shared)", eps_c * 100, ".3f", "%")
    rep.kv("contribution of m_bare (own)", mb_c * 100, ".3f", "%")
    rep.line()
    u = t18("foil_uncertainties")
    n = int(u["mc_samples"])
    out = lib_dg.monte_carlo(f, val, unc, n, int(u["seed"]))
    rep.line(f"Monte Carlo (JCGM 101), {n} samples")
    for key in ("R_Cd",):
        a = out[key]
        lo, hi = np.percentile(a, [2.5, 97.5])
        rep.kv(f"{key}: mean", float(a.mean()), ".5g")
        rep.kv(f"{key}: u_rel %", float(a.std() / a.mean() * 100), ".3f")
        rep.kv(f"{key}: 95 % interval low", float(lo), ".5g")
        rep.kv(f"{key}: 95 % interval high", float(hi), ".5g")
    save(rep, "l_correlation")


if __name__ == "__main__":
    main()
