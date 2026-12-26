"""Lesson sec-ch30-h-hpge: the efficiency fit is correlated across energies;
ratio of two lines versus the quadrature sum; the full HPGe budget of a
Lu-177 208.37 keV assay; writes chapters/30/_30-gen-hpgebudget.qmd
(tbl-ch30-hpgebudget).

    python companion/ch30/l_h_hpge.py
"""
import math
import os

import numpy as np

import calib as k
import common as c
import model as m
from common import Report

SAVE = "companion/ch30/expected/l_h_hpge.txt"
E1, E2 = 112.9498, 208.3662
NAMES = {"count": "شمارش خالص قله",
         "eps": "بازده قله (برازش)",
         "I": "احتمال گسیل گاما",
         "geo": "موقعیت چشمه و هندسه",
         "sum": "تصحیح جمع هم‌زمانی",
         "dead": "زمان مرده و ساعت زمان زنده",
         "time": "زمان تصحیح واپاشی"}
FROM = {"count": "شمارش پواسون (درس @sec-ch30-d-peak)",
        "eps": "برازش (درس @sec-ch30-d-efficiency)",
        "I": "داده ارزیابی‌شده: $0.04/10.41$",
        "geo": "داوری",
        "sum": "داوری",
        "dead": "داوری",
        "time": "$20$ ثانیه برای لوتسیم"}
CLS = {"random": "تصادفی", "systematic": "سیستماتیک"}
TYPE = {"A": "الف", "B": "ب"}


def vec(fit: dict, e_kev: float) -> np.ndarray:
    x = math.log(e_kev / fit["e0"])
    return np.array([x ** j for j in range(len(fit["beta"]))])


def pair(fit: dict, ea: float, eb: float) -> dict:
    va, vb = vec(fit, ea), vec(fit, eb)
    cv = fit["cov"]
    ua, ub = math.sqrt(va @ cv @ va), math.sqrt(vb @ cv @ vb)
    cab = float(va @ cv @ vb)
    rho = cab / (ua * ub)
    return {"ua": ua, "ub": ub, "rho": rho,
            "quad": math.hypot(ua, ub), "ratio": math.sqrt(ua ** 2 + ub ** 2 - 2 * cab)}


def count_record(fit: dict) -> dict:
    """Synthetic 208.37 keV count record of the Lu-177 source (teaching)."""
    h = c.t30("hpge_assay_inputs")
    t = h["live_time_s"]
    eps = k.eps_true(E2)
    i208 = c.gamma_I("Lu-177", E2)
    fw = k.fwhm_hpge(E2)
    win = c.t30("limits_inputs")["window_fwhm_factor"]
    b = m.background_counts(k.background_rate, E2, fw, win, t)
    rng = np.random.default_rng(3010)
    n_true = h["source_a_Bq"] * eps * i208 * t
    g = float(rng.poisson(n_true + b))
    b1, b2 = float(rng.poisson(b)), float(rng.poisson(b))
    net, u = m.roi_net(g, b1, b2, 1, 1)      # side windows as wide as the ROI
    return {"t": t, "eps_true": eps, "I": i208, "fwhm": fw, "B": b,
            "n_true": n_true, "G": g, "B1": b1, "B2": b2, "net": net, "u": u}


def main() -> None:
    rep = Report()
    rec = k.calibration_record()
    fit = k.fit_efficiency(rec)
    rep.line(f"Efficiency fit: {len(rec)} lines, degree {fit['deg']}, "
             f"chi2 = {fit['chi2']:.2f}, dof = {fit['dof']}")
    rep.line()
    rep.line("ln(eps) from the fit at selected energies (relative u)")
    rows = []
    for e in (E1, E2, 356.0129, 661.657, 1332.492):
        eps, u = k.eps_fit(fit, e)
        rows.append([e, eps, u * 100, k.eps_true(e)])
    rep.table(["E/keV", "eps fit", "u %", "eps true"], rows, [".2f", ".5f", ".3f", ".5f"])
    rep.line()
    rep.line("Ratio of two efficiencies: independent vs correlated")
    rows = []
    for ea, eb in ((E1, E2), (E2, 356.0129), (E2, 378.5036), (E2, 661.657), (E2, 1332.492)):
        p = pair(fit, ea, eb)
        rows.append([f"{ea:.0f}/{eb:.0f}", p["ua"] * 100, p["ub"] * 100, p["rho"],
                     p["quad"] * 100, p["ratio"] * 100])
    rep.table(["lines", "u_a %", "u_b %", "rho", "quad %", "ratio %"], rows,
              ["s", ".3f", ".3f", ".3f", ".3f", ".3f"])
    rep.line()
    cr = count_record(fit)
    rep.line("Synthetic 208.37 keV record of the Lu-177 source")
    rep.kv("live time", cr["t"], ".0f", "s")
    rep.kv("FWHM at 208.37 keV", cr["fwhm"], ".3f", "keV")
    rep.kv("expected background in ROI", cr["B"], ".1f", "counts")
    rep.kv("gross counts G", cr["G"], ".0f")
    rep.kv("side window B1", cr["B1"], ".0f")
    rep.kv("side window B2", cr["B2"], ".0f")
    rep.kv("net N = G - (B1+B2)/2", cr["net"], ".0f")
    rep.kv("u(N)", cr["u"], ".1f")
    rep.kv("u(N)/N", cr["u"] / cr["net"] * 100, ".4f", "%")
    rep.line()
    h = c.t30("hpge_assay_inputs")
    eps, ueps = k.eps_fit(fit, E2)
    ig = c.gamma_I("Lu-177", E2)
    ui = 0.04 / 10.41
    a_hat = cr["net"] / (eps * ig * cr["t"])
    rep.kv("A = N/(eps I t)", a_hat, ".4e", "Bq")
    rep.kv("true source activity", h["source_a_Bq"], ".4e", "Bq")
    rep.kv("A_hat/A_true - 1", (a_hat / h["source_a_Bq"] - 1) * 100, ".3f", "%")
    rows = k.hpge_budget(fit, E2, cr["net"], cr["u"], (E2, ig, ui),
                         c.lam_s("Lu-177"), 0.0, cr["t"])
    res = k.combine(rows)
    tab = [[x["key"], x["type"], x["cls"], x["u"] * x["c"] * 100, s * 100]
           for x, s in zip(rows, res["shares"])]
    rep.line()
    rep.table(["input", "type", "class", "c*u %", "var share %"], tab,
              ["s", "s", "s", ".4f", ".2f"])
    uc = res["uc"]
    rep.kv("u_c", uc * 100, ".4f", "%")
    rep.kv("U (k=2)", res["U"] * 100, ".4f", "%")
    rep.kv("random subtotal", res["random"] * 100, ".4f", "%")
    rep.kv("systematic subtotal", res["systematic"] * 100, ".4f", "%")
    rep.kv("u_c if eps were known exactly",
           math.sqrt(uc ** 2 - (rows[1]["cu"]) ** 2) * 100, ".4f", "%")
    rep.save(SAVE)

    lines = ["<!-- GENERATED by companion/ch30/l_h_hpge.py; do not edit. -->", "",
             "| ورودی | از کجا | نوع ارزیابی | رده خطا | مؤلفه عدم قطعیت (٪) | سهم از واریانس (٪) |",
             "|-----------|-----------|-----|------|------|------|"]
    for x, s in zip(rows, res["shares"]):
        lines.append(f"| {NAMES[x['key']]} | {FROM[x['key']]} | {TYPE[x['type']]} | {CLS[x['cls']]} | "
                     f"[{x['cu'] * 100:.3f}]{{.ltr}} | [{s * 100:.2f}]{{.ltr}} |")
    lines.append(f"| زیرجمع تصادفی | | | | [{res['random'] * 100:.3f}]{{.ltr}} | "
                 f"[{(res['random'] / uc) ** 2 * 100:.2f}]{{.ltr}} |")
    lines.append(f"| زیرجمع سیستماتیک | | | | [{res['systematic'] * 100:.3f}]{{.ltr}} | "
                 f"[{(res['systematic'] / uc) ** 2 * 100:.2f}]{{.ltr}} |")
    ud = c.t30("puzzle")["u_dilution"]
    uv = math.hypot(uc, ud)
    lines.append(f"| **$u_c$ فعالیت قطره** | | | | [{uc * 100:.3f}]{{.ltr}} | [100]{{.ltr}} |")
    lines.append(f"| ضریب رقیق‌سازی | توزین؛ داوری | ب | سیستماتیک | [{ud * 100:.3f}]{{.ltr}} | |")
    lines.append(f"| **$u_c$ فعالیت ویال** | | | | [{uv * 100:.3f}]{{.ltr}} | |")
    lines.append(f"| **عدم قطعیت گسترش‌یافته ویال** $U$ ($k=2$) | | | | [{2 * uv * 100:.3f}]{{.ltr}} | |")
    lines.append("")
    lines.append(r": بودجه عدم قطعیت خط $208.4\ \mathrm{keV}$ از $^{177}\mathrm{Lu}$ با آشکارساز ژرمانیم آموزشی. مؤلفه هر سطر نسبی است. "
                 "ورودی‌ها مستقل‌اند و سهم‌ها از **واریانس** فعالیت قطره‌اند. مقدارهای داوری فرض آموزشی‌اند. "
                 "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch30-hpgebudget}")
    path = os.path.join(c.HERE, "..", "..", "chapters", "30", "_30-gen-hpgebudget.qmd")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
