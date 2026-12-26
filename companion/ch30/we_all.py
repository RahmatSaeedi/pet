"""Worked examples WE 30-1 ... WE 30-5, WE 30-7, WE 30-8 of Chapter 30.
Each prints a short block saved as expected/we<n>.txt.

    python companion/ch30/we_all.py
"""
import math

import numpy as np

import common as c
import calib as k
import model
from common import Report, save


def inp():
    return c.t30("we_inputs")


def we1() -> None:
    """Lu-177 208.37 keV peak shared with the isomer; isomer fixed by 378.5 keV."""
    w, h = inp(), c.t30("hpge_assay_inputs")
    fit = k.fit_efficiency(k.calibration_record())
    t = w["lu_count_s"]
    ap = w["lu_count_a_Bq"]
    am = ap * w["lu_rho_t"]
    ip, im208, im378 = 0.1041, 0.554, 0.294
    e1, e2 = 208.37, 378.50
    cdec = model.decay_during_count(c.lam_s("Lu-177"), t)
    n1 = t * k.eps_true(e1) * (ap * ip + am * im208) / cdec
    n2 = t * k.eps_true(e2) * am * im378 / cdec
    eps1, ue1 = k.eps_fit(fit, e1)
    eps2, ue2 = k.eps_fit(fit, e2)
    # [start: lu]
    am_est = n2 / (eps2 * im378 * t)
    n_iso = am_est * eps1 * im208 * t
    n_p = n1 - n_iso
    ap_naive = n1 / (eps1 * ip * t)
    ap_est = n_p / (eps1 * ip * t)
    # [end: lu]
    rep = Report()
    rep.kv("net counts 208.37 keV", n1, ".0f", "")
    rep.kv("net counts 378.50 keV", n2, ".0f", "")
    rep.kv("eps(208.37), eps(378.50)", f"{eps1:.5f}, {eps2:.5f}", "", "")
    rep.kv("isomer activity from 378.5 keV", am_est, ".1f", "Bq")
    rep.kv("isomer counts inside 208.37 peak", n_iso, ".1f", "")
    rep.kv("isomer share of the 208.37 peak", n_iso / n1, ".5f", "")
    rep.kv("A(Lu-177) ignoring the isomer", ap_naive, ".1f", "Bq")
    rep.kv("A(Lu-177) after subtraction", ap_est, ".1f", "Bq")
    rep.kv("bias if ignored (base: corrected)", ap_naive / ap_est - 1.0, "+.5f", "")
    rep.kv("decay-in-count factor", cdec, ".6f", "")
    rep.kv("A(Lu-177) at count start", ap_est * cdec, ".1f", "Bq")
    rep.kv("true A used to make the data", ap, ".1f", "Bq")
    rep.kv("u(N378)/N378 counting", 1.0 / math.sqrt(n2), ".4f", "")
    rep.kv("u(isomer counts)/N208 (counting+eps)", (n_iso / n1) * math.hypot(1 / math.sqrt(n2), ue2), ".6f", "")
    save(rep, "we1")


def we2() -> None:
    """Mo-99 739.5 keV, 7200 s, sidebands n/2m = 0.5: decision and A_D."""
    w, li, lp = inp(), c.t30("limits_inputs"), c.t30("limits_products")
    fit = k.fit_efficiency(k.calibration_record())
    e, i, t = 739.5, c.gamma_I("Mo-99", 739.5), w["mo_count_s"]
    eps = k.eps_fit(fit, e)[0] * model.lead_transmission(e, lp["pb_mm"])
    fw = k.fwhm_hpge(e)
    b = model.background_counts(k.background_rate, e, fw, li["window_fwhm_factor"], t)
    # [start: roi]
    g, sb = w["mo_gross"], w["mo_sideband_sum"]
    ratio = lp["sideband_ratio"]
    bhat = ratio * sb            # B estimated from the side windows
    s0, lc, ld = model.currie(bhat, ratio, li["k_alpha"], li["k_beta"])
    s = g - bhat
    u = math.sqrt(g + ratio ** 2 * sb)
    # [end: roi]
    rep = Report()
    rep.kv("eps_eff (fit x lead)", eps, ".5f", "")
    rep.kv("expected background B", b, ".2f", "counts")
    rep.kv("gross N_g, sidebands B1+B2", f"{g:.0f}, {sb:.0f}", "", "")
    rep.kv("B_hat = 0.5 (B1+B2)", bhat, ".1f", "counts")
    rep.kv("sigma0 (from B_hat)", s0, ".3f", "counts")
    rep.kv("L_C, L_D (from B_hat)", f"{lc:.2f}, {ld:.2f}", "", "counts")
    rep.kv("A_D", model.activity_limit(ld, eps, i, t), ".2f", "Bq")
    rep.kv("net S = N_g - B_hat", s, ".1f", "counts")
    rep.kv("u(S) (from the data)", u, ".2f", "counts")
    rep.kv("S above L_C?", "yes" if s > lc else "no", "", "")
    rep.kv("S above L_D?", "yes" if s > ld else "no", "", "")
    rep.kv("A(Mo-99) = S/(eps I t)", s / (eps * i * t), ".2f", "Bq")
    rep.kv("relative u(S)/S", u / s, ".3f", "")
    save(rep, "we2")


def we3() -> None:
    w = inp()
    # [start: dc]
    rows = k.dc_budget("F-18")
    r = k.combine(rows)
    # [end: dc]
    rep = Report()
    tab = [[x["key"], x["type"], x["cls"][:4], x["c"], x["u"], x["cu"], v]
           for x, v in zip(rows, r["shares"])]
    rep.table(["input", "A/B", "class", "c", "u", "c*u", "share"], tab,
              ["s", "s", "s", ".5f", ".5f", ".5f", ".4f"])
    rep.kv("u_c relative", r["uc"], ".5f", "")
    rep.kv("U (k = 2) relative", r["U"], ".5f", "")
    rep.kv("random subtotal", r["random"], ".5f", "")
    rep.kv("systematic subtotal", r["systematic"], ".5f", "")
    lam = c.lam_s("F-18")
    f = math.exp(lam * w["dc_delay_min"] * 60.0)
    a0 = w["dc_reading_MBq"] * f
    rep.kv("decay factor 20 min", f, ".5f", "")
    rep.kv("A at reference time", a0, ".2f", "MBq")
    rep.kv("U at reference time", a0 * r["U"], ".2f", "MBq")
    save(rep, "we3")


def we4() -> None:
    w = inp()
    t = np.array(w["ga_t_min"], dtype=float)
    n = np.array(w["ga_counts"], dtype=float)
    # [start: wls]
    lam, c0, cov, chi2, dof, res = model.wls_exp(t, n)
    u_lam = math.sqrt(cov[1, 1])
    th, u_th = model.half_life_from_lambda(lam, u_lam)
    # [end: wls]
    ref = c.data.half_life("Ga-68", "min")
    rep = Report()
    rep.line("t_min   N      ln N")
    for ti, ni in zip(t, n):
        rep.line(f"{ti:5.0f} {ni:7.0f} {math.log(ni):9.5f}")
    rep.kv("lambda", lam, ".6f", "1/min")
    rep.kv("u(lambda)", u_lam, ".6f", "1/min")
    rep.kv("T_half", th, ".2f", "min")
    rep.kv("u(T_half)", u_th, ".2f", "min")
    rep.kv("evaluated T_half (ENSDF)", ref, ".2f", "min")
    rep.kv("normalised difference", (th - ref) / u_th, "+.2f", "")
    rep.kv("chi2, dof", f"{chi2:.2f}, {dof}", "", "")
    rep.kv("residuals", ", ".join(f"{x:+.2f}" for x in res), "", "")
    save(rep, "we4")


def we5() -> None:
    w = inp()
    target = w["target_level"]
    m = c.t30("shelf_times")
    cases = [("Mo-99", "Tc-99m", "h", 0.8764, c.t30("mo99_eluate")["x_e"]),
             ("Ge-68", "Ga-68", "h", 1.0, c.data.reg("gen_ge68.breakthrough_teaching")),
             ("Lu-177m", "Lu-177", "d", 0.227, c.data.reg("chains04.lu177m_ratio_eob"))]
    rep = Report()
    rep.line(f"time for the share A_i/(A_i+A_p) to reach {target:.0e}")
    rows = []
    for imp, prod, unit, b, x0 in cases:
        lp = math.log(2) / c.data.half_life(prod, unit)
        li = math.log(2) / c.data.half_life(imp, unit)
        # [start: grow]
        rho_t = model.ratio_from_share(target)
        t_free = math.log(rho_t / x0) / (lp - li)
        # [end: grow]
        lo, hi = 0.0, 10.0 * t_free
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if float(model.mo_tc_ratio(x0, li, lp, b, mid)) < rho_t:
                lo = mid
            else:
                hi = mid
        rows.append([f"{imp} in {prod}", unit, x0, t_free, 0.5 * (lo + hi),
                     0.5 * (lo + hi) / t_free - 1.0])
    rep.table(["pair", "unit", "x0", "t free", "t regrown", "late"], rows,
              ["s", "s", ".1e", ".3f", ".3f", "+.4f"])
    save(rep, "we5")


def we7() -> None:
    fit = k.fit_efficiency(k.calibration_record())
    rows = k.calibration_record()
    e1, e2, e = 661.657, 1173.228, 898.0
    p = {r["E"]: r for r in rows}
    r1 = min(rows, key=lambda r: abs(r["E"] - e1))
    r2 = min(rows, key=lambda r: abs(r["E"] - e2))
    x1, x2 = math.log(r1["E"] / 300), math.log(r2["E"] / 300)
    y1, y2 = math.log(r1["eps"]), math.log(r2["eps"])
    x = math.log(e / 300)
    # [start: interp]
    y = y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    # [end: interp]
    ef, uf = k.eps_fit(fit, e)
    rep = Report()
    rep.kv("point 1 (E, eps)", f"{r1['E']:.1f}, {r1['eps']:.5f}", "", "")
    rep.kv("point 2 (E, eps)", f"{r2['E']:.1f}, {r2['eps']:.5f}", "", "")
    rep.kv("log-log interpolation at 898 keV", math.exp(y), ".5f", "")
    rep.kv("fitted curve at 898 keV", ef, ".5f", "")
    rep.kv("u(eps) from the fit (relative)", uf, ".4f", "")
    rep.kv("true value of the teaching detector", k.eps_true(e), ".5f", "")
    rep.kv("interpolation / true - 1", math.exp(y) / k.eps_true(e) - 1.0, "+.4f", "")
    rep.kv("fit / true - 1", ef / k.eps_true(e) - 1.0, "+.4f", "")
    save(rep, "we7")


def we8() -> None:
    w = inp()
    dc = k.combine(k.dc_budget("F-18"))
    hp_rows = k.hpge_budget(k.fit_efficiency(k.calibration_record()), 511.0, 1.0e6, 1.0e3,
                            (511.0, 1.0, 0.0), c.lam_s("F-18"), 20.0, 1800.0)
    hp = k.combine(hp_rows)
    a1 = w["dc_reading_MBq"] * math.exp(c.lam_s("F-18") * w["dc_delay_min"] * 60.0)
    a2 = w["hp_a_MBq"]
    # [start: compare]
    u1, u2 = a1 * dc["uc"], a2 * w["hp_u_rel"]
    # correlation if both calibrations share one reference solution
    u_ref = c.t30("assay_inputs")["ref_source_rel"]
    r_ref = u_ref ** 2 / (dc["uc"] * w["hp_u_rel"])
    # [end: compare]
    rep = Report()
    rep.kv("A dose calibrator", a1, ".2f", "MBq")
    rep.kv("u (k = 1)", u1, ".3f", "MBq")
    rep.kv("A HPGe", a2, ".2f", "MBq")
    rep.kv("u (k = 1)", u2, ".3f", "MBq")
    rep.line("511 keV budget without the emission probability (relative u in %):")
    rep.line("  " + ", ".join(f"{x['key']} {x['cu'] * 100:.3f}" for x in hp_rows if x["key"] != "I"))
    rep.kv("  u_c of that budget", hp["uc"] * 100, ".3f", "%")
    rep.kv("r if a 1 % reference is shared", r_ref, ".3f", "")
    for r in (0.0, r_ref):
        rep.kv(f"z with correlation {r:.2f}", model.compare_en(a1, u1, a2, u2, r), "+.3f", "")
    rep.kv("relative difference (base: HPGe)", a1 / a2 - 1.0, "+.4f", "")
    save(rep, "we8")


if __name__ == "__main__":
    for f in (we1, we2, we3, we4, we5, we7, we8):
        f()
