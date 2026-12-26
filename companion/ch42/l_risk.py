"""Lesson d-risk: from the hazard curve to a failure frequency through a fragility curve.

P_F = integral lambda(a) f_c(a) da, with f_c the density of the lognormal capacity
(median A_m, log-standard-deviation beta_c). For a power-law hazard lambda = K a^-k the
integral is exact: P_F = lambda(A_m) exp(k^2 beta_c^2 / 2). The fragility inputs are
teaching values (A-830); the failure is of a generic component, not of any facility.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

Report = c.Report

GM = c.GM["pga"]
NN = 32


def main():
    r = Report()
    zs = np.logspace(math.log10(0.02), math.log10(6.0), 400)
    lam = np.array([m.hazard(c.SOURCES, z, GM, NN, NN) for z in zs])
    am, bc = c.LIFE["fragility_am_g"], c.LIFE["fragility_beta"]
    lam_am = m.hazard(c.SOURCES, am, GM, NN, NN)
    e = 1e-3
    k = -(math.log(m.hazard(c.SOURCES, am * (1 + e), GM, NN, NN)) - math.log(m.hazard(c.SOURCES, am * (1 - e), GM, NN, NN))) / (math.log(1 + e) - math.log(1 - e))
    r.line(f"fragility: median capacity A_m = {am} g, beta_c = {bc}")
    r.line(f"hazard at A_m: lambda = {lam_am:.4e} /a; local slope k = {k:.3f}")
    pf = m.pf_numeric(zs, lam, am, bc)
    cf = m.pf_power_law(k, am, bc, lam_am)
    r.line(f"P_F numeric (convolution on {len(zs)} points in ln a) = {pf:.4e} /a")
    r.line(f"P_F power-law closed form lambda(Am) exp(k^2 b^2/2)   = {cf:.4e} /a")
    r.line(f"ratio closed/numeric = {cf / pf:.4f}")
    mid = 0.5 * (zs[1:] + zs[:-1])
    fc = m.ndtr((np.log(mid) - math.log(am)) / bc)
    pf2 = float(np.sum(fc * (lam[:-1] - lam[1:])))
    r.line(f"P_F by the other form, integral F_c(a) (-d lambda)       = {pf2:.4e} /a")
    r.line(f"  relative difference {pf2 / pf - 1:+.2e}  (same hazard, other integral)")
    r.line(f"P_F / lambda(A_m) = {pf / lam_am:.3f}   (exp(k^2 b^2/2) = {math.exp(0.5 * (k * bc) ** 2):.3f})")
    r.line()
    r.line("sensitivity of P_F to the capacity scatter beta_c (hazard fixed)")
    rows = []
    for b_ in (0.2, 0.3, 0.4, 0.5, 0.6):
        p = m.pf_numeric(zs, lam, am, b_)
        rows.append([b_, p, p / lam_am, math.exp(0.5 * (k * b_) ** 2)])
    r.table(["beta_c", "P_F [1/a]", "P_F/lam(Am)", "exp(k2b2/2)"], rows, [".1f", ".4e", ".3f", ".3f"])
    r.line()
    r.line("sensitivity of P_F to the capacity median A_m (beta_c fixed)")
    rows = []
    for a_ in (0.6, 0.8, 1.0, 1.25, 1.5):
        p = m.pf_numeric(zs, lam, a_, bc)
        rows.append([a_, m.hazard(c.SOURCES, a_, GM, NN, NN), p])
    r.table(["A_m [g]", "lambda(A_m)", "P_F [1/a]"], rows, [".2f", ".3e", ".3e"])
    r.line()
    r.line("sensitivity of P_F to the hazard: sigma of the ground-motion model x 0.7, 1.3")
    for sc in (0.7, 1.0, 1.3):
        lam2 = np.array([m.hazard(c.SOURCES, z, GM, NN, NN, sigma_scale=sc) for z in zs])
        r.line(f"  sigma x {sc}: P_F = {m.pf_numeric(zs, lam2, am, bc):.4e} /a")
    c.publish(risk_pf2=pf2, risk_pf=pf, risk_closed=cf, risk_k=k, risk_lam_am=lam_am, risk_ratio=pf / lam_am)
    r.save(c.out("l_risk"))


if __name__ == "__main__":
    main()
