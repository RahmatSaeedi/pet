"""WE 18-2: Cd ratio, Hogdahl f and Westcott epithermal index from gold and
cobalt at the in-core teaching position (eq-ch06-f-from-rcd, eq-ch18-index),
with Monte Carlo uncertainties, a consistency test of the two monitors, the
F_Cd sensitivity and the use of the index for Lu-176 (g far from 1).

    python companion/ch18/we2_cdratio.py
"""
import math
import os
import re

import numpy as np

from common import (E0, ECD, Report, g_w, i0, i0_unc, model, save, sigma0,
                    sigma0_unc, t18)
import foil_record

N_MC = 200000
CH06_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                        "ch06", "expected", "we3_hogdahl.txt")


def g_ch06_38c() -> float:
    """Lu-176 Westcott g at the 38 C moderator, as printed by Chapter 6."""
    with open(CH06_OUT, encoding="utf-8") as fh:
        m = re.search(r"Lu-176 g\(T\) from resonance parameters \.+ ([\d.]+)",
                      fh.read())
    return float(m.group(1))


def main() -> None:
    rep = Report()
    rec = foil_record.build()
    cdp = t18("cd_pair")
    w = model.westcott_w(E0, ECD)
    r_au = rec.bare.counts / rec.cd.counts
    data_in = {"Au-197": (r_au, 0.00765), "Co-59": (cdp["rcd_co"], cdp["rel_unc"])}
    rep.line("Inputs: R_Cd and its relative uncertainty (Au: correlated budget of")
    rep.line("lesson g-correlation; Co: synthetic record), evaluated sigma0 and I0")
    rng = np.random.default_rng(1802)
    res = {}
    rows = []
    for m, (r, ur) in data_in.items():
        s0n = model.s0_value(i0(m), sigma0(m), E0, ECD)
        f0 = (r - 1) * i0(m) / sigma0(m)
        x0 = model.index_from_rcd(r, g_w(m), s0n, w)
        rr = r * (1 + ur * rng.standard_normal(N_MC))
        ss = sigma0(m) + sigma0_unc(m) * rng.standard_normal(N_MC)
        ii = i0(m) + i0_unc(m) * rng.standard_normal(N_MC)
        ff = (rr - 1) * ii / ss
        s0s = 2 / math.sqrt(math.pi) * (ii - 2 * math.sqrt(E0 / ECD) * ss) / ss
        xx = g_w(m) / (rr * (s0s + w) - s0s)
        res[m] = (ff.mean(), ff.std(), xx.mean(), xx.std())
        rows.append([m, r, ur * 100, f0, ff.std() / ff.mean() * 100, x0,
                     xx.std() / xx.mean() * 100])
    rep.table(["monitor", "R_Cd", "u_R %", "f", "u_f %", "index", "u_idx %"], rows,
              ["s", ".5f", ".2f", ".3f", ".2f", ".5f", ".2f"])
    rep.line()
    rep.line("Weighted means (weights 1/sd^2) and consistency of the two monitors")
    for k, lab in ((0, "f"), (2, "index")):
        a, b = res["Au-197"], res["Co-59"]
        wa, wb = 1 / a[k + 1] ** 2, 1 / b[k + 1] ** 2
        mean = (wa * a[k] + wb * b[k]) / (wa + wb)
        z = (a[k] - b[k]) / math.hypot(a[k + 1], b[k + 1])
        rep.kv(f"{lab}: weighted mean", mean, ".4f")
        rep.kv(f"{lab}: standard uncertainty", 1 / math.sqrt(wa + wb), ".4f")
        rep.kv(f"{lab}: (Au - Co) / combined sd", z, ".2f")
    rep.line()
    rep.line("If the true Cd transmission is F_Cd = 0.99 for both monitors")
    for m, (r, _) in data_in.items():
        s0n = model.s0_value(i0(m), sigma0(m), E0, ECD)
        f1 = (0.99 * r - 1) * i0(m) / sigma0(m)
        x1 = model.index_from_rcd(r, g_w(m), s0n, w, 0.99)
        f0 = (r - 1) * i0(m) / sigma0(m)
        x0 = model.index_from_rcd(r, g_w(m), s0n, w)
        rep.kv(f"{m}: f change", (f1 / f0 - 1) * 100, ".2f", "%")
        rep.kv(f"{m}: index change", (x1 / x0 - 1) * 100, ".2f", "%")
    rep.line()
    # use for Lu-176 at the same position
    s0a = model.s0_value(i0("Au-197"), sigma0("Au-197"), E0, ECD)
    idx = model.index_from_rcd(r_au, g_w("Au-197"), s0a, w)
    rb = model.rate_from_counts(rec.bare.counts, rec.bare.n_t, rec.lam, rec.t_irr,
                                rec.t_d, rec.t_c, rec.eps, rec.i_g, rec.t_live)
    phi_w = rb / (sigma0("Au-197") * 1e-24 * (g_w("Au-197") + idx * s0a))
    phi_th = rb * (1 - 1 / r_au) / (sigma0("Au-197") * 1e-24)
    phi_epi = rb / (r_au * i0("Au-197") * 1e-24)
    lu = "Lu-176"
    s0l = model.s0_value(i0(lu), sigma0(lu), E0, ECD)
    g_tab = g_w(lu)                      # table value at 293.6 K
    g_38 = g_ch06_38c()                  # Ch 6, rebuilt at 38 C (D-061)
    r_h = sigma0(lu) * 1e-24 * phi_th + i0(lu) * 1e-24 * phi_epi
    rep.line("Lu-176 capture rate per nucleus at the same position (38 C)")
    rep.kv("Lu-176: s0", s0l, ".4f")
    rep.kv("Lu-176: g at 293.6 K (table)", g_tab, ".3f")
    rep.kv("Lu-176: g at 38 C (Ch 6 output)", g_38, ".4f")
    r_w = phi_w * sigma0(lu) * 1e-24 * (g_38 + idx * s0l)
    r_w293 = phi_w * sigma0(lu) * 1e-24 * (g_tab + idx * s0l)
    r_hg = g_38 * sigma0(lu) * 1e-24 * phi_th + i0(lu) * 1e-24 * phi_epi
    rep.kv("Westcott phi_W sigma0 (g + index s0)", r_w, ".4e", "1/s")
    rep.kv("Westcott with the 293.6 K g", r_w293, ".4e", "1/s")
    rep.kv("effect of g(38 C) vs g(293.6 K)", (r_w / r_w293 - 1) * 100, ".2f", "%")
    rep.kv("Hogdahl without g", r_h, ".4e", "1/s")
    rep.kv("Hogdahl with g on phi_th only", r_hg, ".4e", "1/s")
    rep.kv("Westcott / Hogdahl without g", r_w / r_h, ".3f")
    rep.kv("Hogdahl without g, low by", (1 - r_h / r_w) * 100, ".1f", "%")
    rep.kv("Westcott / Hogdahl with g", r_w / r_hg, ".4f")
    save(rep, "we2_cdratio")


if __name__ == "__main__":
    main()
