"""Lesson sec-ch30-e-mda: detection limits of the campus long-lived impurities
(Mo-99 in Tc-99m, Ge-68 in Ga-68, Lu-177m in Lu-177) with the teaching HPGe.

    python companion/ch30/l_e_mda.py
"""
import math

import calib as k
import common as c
from common import Report, csv, model, save

# line used, probability per decay, counted product (see the lesson)
CASES = [
    ("Mo-99 in Tc", "Mo-99", 739.5, 0.122, "Mo-99", "tc99m_aliquot_MBq"),
    ("Ge-68 in Ga", "Ga-68", 1077.34, 0.0322, "Ge-68", "ga68_at_elution_MBq"),
    ("Lu-177m in Lu", "Lu-177m", 378.5036, 0.294, "Lu-177m", "lu177_aliquot_MBq"),
]


def limits():
    li = c.t30("limits_inputs")
    lp = c.t30("limits_products")
    fit = k.fit_efficiency(k.calibration_record())
    out = []
    for name, src, e, i, imp, pkey in CASES:
        t = li["count_s"][imp]
        eps, u_eps = k.eps_fit(fit, e)
        if imp == "Mo-99":                       # 6 mm of lead in front
            eps_eff = eps * model.lead_transmission(e, lp["pb_mm"])
        else:
            eps_eff = eps
        fw = k.fwhm_hpge(e)
        b = model.background_counts(k.background_rate, e, fw,
                                    li["window_fwhm_factor"], t)
        s0, lc, ld = model.currie(b, lp["sideband_ratio"], li["k_alpha"], li["k_beta"])
        a_c = model.activity_limit(lc, eps_eff, i, t)
        a_d = model.activity_limit(ld, eps_eff, i, t)
        prod_mbq = lp[pkey]
        out.append({"name": name, "E": e, "I": i, "t": t, "eps": eps, "eps_eff": eps_eff,
                    "fwhm": fw, "B": b, "s0": s0, "lc": lc, "ld": ld, "a_c": a_c,
                    "a_d": a_d, "prod": prod_mbq, "rho_d": a_d / (prod_mbq * 1e6)})
    return out


def main() -> None:
    rep = Report()
    res = limits()
    rows = [[r["name"], r["E"], r["I"] * 100, r["eps_eff"], r["fwhm"], r["t"], r["B"]]
            for r in res]
    rep.table(["case", "E keV", "I %", "eps_eff", "FWHM", "t s", "B"], rows,
              ["s", ".2f", ".2f", ".5f", ".3f", ".0f", ".2f"])
    rep.line()
    rows = [[r["name"], r["s0"], r["lc"], r["ld"], r["a_c"], r["a_d"], r["prod"],
             r["rho_d"]] for r in res]
    rep.table(["case", "sigma0", "L_C", "L_D", "A_C Bq", "A_D Bq", "A_prod",
               "A_D/A_p"], rows, ["s", ".2f", ".2f", ".2f", ".2f", ".2f", ".0f", ".2e"])
    rep.line()
    # effect of the counting time on A_D for the isomer: A_D ~ 1/t for large B
    r = res[2]
    rep.line("Lu-177m: A_D against counting time (line 378.50 keV)")
    rows = []
    li = c.t30("limits_inputs")
    for t in (900.0, 3600.0, 14400.0, 86400.0):
        b = model.background_counts(k.background_rate, r["E"], r["fwhm"],
                                    li["window_fwhm_factor"], t)
        s0, lc, ld = model.currie(b, 0.5)
        rows.append([t, b, ld, model.activity_limit(ld, r["eps_eff"], r["I"], t)])
    rep.table(["t s", "B", "L_D", "A_D Bq"], rows, [".0f", ".2f", ".2f", ".3f"])
    rep.line()
    # Ge-68: the product Ga-68 has the same 1077 keV line; wait for it to decay
    g = res[1]
    lam = math.log(2) / c.data.half_life("Ga-68", "h")
    lp = c.t30("limits_products")
    a_p0 = lp["ga68_at_elution_MBq"] * 1e6
    t8 = lp["ge68_wait_h"]
    rep.line("Ge-68: product Ga-68 left under the same 1077 keV line")
    rep.kv("product activity at elution", a_p0, ".3e", "Bq")
    rep.kv("left after the register wait", a_p0 * math.exp(-lam * t8), ".3e", "Bq")
    rep.kv("  at wait (h)", t8, ".1f", "h")
    rep.kv("  in units of A_D", a_p0 * math.exp(-lam * t8) / g["a_d"], ".3e", "")
    for f in (1.0, 0.1):
        tw = math.log(a_p0 / (f * g["a_d"])) / lam
        rep.kv(f"wait for remnant = {f} A_D", tw, ".1f", "h")
        rep.kv("  in half-lives", tw * lam / math.log(2), ".1f", "")
    save(rep, "l_e_mda")
    csv("mda-time", ["t_s", "A_D_Bq"], [[x[0], x[3]] for x in rows])


if __name__ == "__main__":
    main()
