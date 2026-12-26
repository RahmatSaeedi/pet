"""Lesson d-uhs: the uniform hazard spectrum and deaggregation.

For each spectral period the hazard curve is computed with that period's ground-motion
coefficients; the UHS ordinate is the level whose annual rate equals 1/T_R for EVERY
period. Deaggregation then asks which magnitudes, distances and epsilons produce each
ordinate, and the scenario spectra show that no single earthquake equals the UHS.
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m
from homayoun.report import write_csv

Report = c.Report

NN = 32
TR = c.LIFE["tr_b"]
MB = np.array([4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5])
RB = np.array([0.0, 10.0, 20.0, 30.0, 45.0, 62.0])


def uhs(tr):
    out = {}
    for k, coef in c.GM.items():
        lam = np.array([m.hazard(c.SOURCES, z, coef, NN, NN) for z in c.Z_GRID])
        out[k] = m.level_at_rate(c.Z_GRID, lam, 1.0 / tr)
    return out


def median_sa(mag, r, coef, h=8.0):
    return float(np.exp(m.gmpe_mu_ln(mag, r, coef, h)))


def main():
    rp = Report()
    u = uhs(TR)
    rp.line(f"uniform hazard spectrum, annual rate 1/{TR:.0f} = {1 / TR:.3e} at EVERY period")
    rows = [[c.PERIOD_OF[k], v, v / u["pga"]] for k, v in u.items()]
    rp.table(["T [s]", "UHS [g]", "UHS/PGA"], rows, [".1f", ".4f", ".3f"])
    for k, v in u.items():
        lam_chk = m.hazard(c.SOURCES, v, c.GM[k], 64, 64)
        assert abs(lam_chk * TR - 1.0) < 2e-2, (k, lam_chk * TR)
    rp.line()
    scen = {}
    rp.line("deaggregation at the UHS level of each period (both sources together)")
    rows = []
    for k in ("pga", "T0p2", "T1p0", "T2p0"):
        frac, mbar, rbar, ebar, tot = m.deaggregate(c.SOURCES, u[k], c.GM[k], MB, RB)
        i, j = np.unravel_index(np.argmax(frac), frac.shape)
        rows.append([c.PERIOD_OF[k], mbar, rbar, ebar, f"{MB[i]:.1f}-{MB[i + 1]:.1f}",
                     f"{RB[j]:.0f}-{RB[j + 1]:.0f}", frac[i, j]])
        scen[k] = (mbar, rbar, ebar)
        c.publish(**{f"uhs_{k}": u[k], f"deagg_mbar_{k}": mbar, f"deagg_rbar_{k}": rbar,
                     f"deagg_ebar_{k}": ebar, f"deagg_tot_{k}": tot})
    rp.table(["T [s]", "mean M", "mean r", "mean eps", "mode M", "mode r", "mode share"], rows,
             [".1f", ".2f", ".1f", ".2f", "s", "s", ".3f"])
    rp.line("  (r in km; eps = sigmas above the median needed to reach the UHS)")
    rp.line()
    k = "T0p2"
    frac, *_ = m.deaggregate(c.SOURCES, u[k], c.GM[k], MB, RB)
    rp.line(f"share of lambda by (M, r) bin at T = {c.PERIOD_OF[k]} s; r in km")
    rp.table(["M \\ r"] + [f"{RB[j]:.0f}-{RB[j + 1]:.0f}" for j in range(len(RB) - 1)],
             [[f"{MB[i]:.1f}-{MB[i + 1]:.1f}"] + list(frac[i]) for i in range(len(MB) - 1)],
             ["s"] + [".3f"] * (len(RB) - 1))
    rp.line()
    rp.line("scenario spectra: median SA for the mean (M, r) of T = 0.2 s and T = 1.0 s,")
    rp.line("each raised by that period's own mean epsilon, against the UHS")
    names = {"A": "T0p2", "B": "T1p0"}
    rows = []
    sp = {}
    for kk, coef in c.GM.items():
        row = [c.PERIOD_OF[kk], u[kk]]
        for nm, ref in names.items():
            mb, rb, eb = scen[ref]
            med = median_sa(mb, rb, coef)
            val = med * math.exp(scen[ref][2] * coef["sigma"])
            row.append(val)
            sp.setdefault(nm, []).append(val)
        rows.append(row)
    rp.table(["T [s]", "UHS", "scen A (0.2 s)", "scen B (1.0 s)"], rows, [".1f", ".4f", ".4f", ".4f"])
    ratios = {nm: [sp[nm][i] / u[kk] for i, kk in enumerate(c.GM)] for nm in sp}
    for nm in sp:
        rp.line(f"scenario {nm}: SA/UHS = " + ", ".join(f"{x:.2f}" for x in ratios[nm]))
    up = []
    for kk in ("pga", "T0p2", "T1p0", "T2p0"):
        mb, rb, eb = scen[kk]
        up.append(u[kk] / median_sa(mb, rb, c.GM[kk]))
    rp.line("UHS over the median of its own mean earthquake at 0, 0.2, 1 and 2 s: " + ", ".join(f"{x:.2f}" for x in up))
    c.publish(uhs_over_median=[float(x) for x in up])
    # the check of the lesson's self-check (4): the PGA deaggregation's OWN mean scenario evaluated at PGA
    # (the PGA column of scenario A above is the 0.2-s deaggregation evaluated at PGA, a different scenario)
    mb, rb, eb = scen["pga"]
    own = median_sa(mb, rb, c.GM["pga"]) * math.exp(eb * c.GM["pga"]["sigma"])
    rp.line(f"PGA deaggregation's own scenario (M {mb:.2f}, r {rb:.1f}, eps {eb:.2f}) at PGA: {own:.4f} g; "
            f"UHS(PGA) {u['pga']:.4f}; ratio {own / u['pga']:.4f}")
    c.publish(uhs_pga_own_scen=own, uhs_pga_own_ratio=own / u["pga"])
    c.publish(uhs_scenA_ratio=ratios["A"], uhs_scenB_ratio=ratios["B"],
              uhs_periods=[c.PERIOD_OF[kk] for kk in c.GM], uhs_values=[u[kk] for kk in c.GM])
    write_csv(c.csv("uhs"), ["T", "uhs", "scenA", "scenB"],
              [[c.PERIOD_OF[kk] if c.PERIOD_OF[kk] > 0 else 0.03, u[kk], sp["A"][i], sp["B"][i]] for i, kk in enumerate(c.GM)])
    rp.save(c.out("l_uhs"))


if __name__ == "__main__":
    main()
