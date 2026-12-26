"""Chapter 30 puzzle: one Lu-177 vial, two instruments, two readings that
differ by more than either uncertainty. Who is right?

The world is SYNTHETIC and set by us (teaching values, register group ch30):
the vial holds A_TRUE of Lu-177 in 5 mL of the teaching vial. The dose
calibrator's Lu-177 setting was made with the same kind of vial and the same
volume on the tall holder (liquid from 8.0 cm above the well floor); the vial
of the puzzle was read on the short holder (4.2 cm). The germanium result
comes from the chapter's synthetic 208.37 keV record of a 500 kBq aliquot,
scaled by a weighed dilution of 1:4000. Both records start from A_TRUE, so
their agreement shows the method of search, not the truth of an instrument.

Each suspect is changed ALONE and the gap is recomputed, so that no cause is
named without being tested (D-928, review list item 4).

    python companion/ch30/puzzle.py
"""
import math
import os

import numpy as np

import calib as k
import common as c
import l_h_hpge as hp
import lib_c as lc
import model as m
from common import Report

SAVE = "companion/ch30/expected/puzzle.txt"
_P = c.t30("puzzle")      # register ch30.puzzle (A-597), all teaching values
A_TRUE = float(_P["a_true_Bq"])        # Bq of Lu-177 in the vial at the reference time
DILUTION = float(_P["dilution"])       # vial activity / aliquot activity (two weighed steps)
U_DILUTION = float(_P["u_dilution"])   # relative standard uncertainty of the dilution
U_CGEO = float(_P["u_cgeo"])           # relative standard uncertainty of the height factor
V_VIAL = float(_P["v_vial_mL"])        # mL, reference source and vial alike
Z_SET = float(_P["holder_set_cm"])     # cm, liquid bottom when the setting was made
Z_VIAL = float(_P["holder_vial_cm"])   # cm, liquid bottom when the vial was read
DAYS_AFTER_EOB = float(_P["days_after_eob"])  # vial measured this long after EOB
RATIO_T0 = float(_P["ratio_t0"])       # Lu-177m / Lu-177 at EOB (teaching; owner of the computed value: Ch 25)
SEED = int(_P["seed"])


def k_vial(nuc: str, z_bottom: float) -> float:
    """Response of the 5 mL vial with its liquid starting at z_bottom."""
    return lc.k_column(nuc, z_bottom, V_VIAL, c.t30("container")["vial_radius_cm"])


def readings() -> dict:
    kv, ks = k_vial("Lu-177", Z_VIAL), k_vial("Lu-177", Z_SET)
    kv_f, ks_f = k_vial("F-18", Z_VIAL), k_vial("F-18", Z_SET)
    dc_rows = k.dc_budget("Lu-177")
    dc = k.combine(dc_rows)
    rng = np.random.default_rng(SEED)
    noise = rng.normal(0.0, dc["random"])
    r_dc = A_TRUE * kv / ks * (1.0 + noise)          # reading with the tall-holder setting
    fit = k.fit_efficiency(k.calibration_record())
    cr = hp.count_record(fit)
    eps, _ = k.eps_fit(fit, hp.E2)
    ig = c.gamma_I("Lu-177", hp.E2)
    rows = k.hpge_budget(fit, hp.E2, cr["net"], cr["u"], (hp.E2, ig, 0.04 / 10.41),
                         c.lam_s("Lu-177"), 0.0, cr["t"])
    hg = k.combine(rows)
    a_aliquot = cr["net"] / (eps * ig * cr["t"])
    a_hp = a_aliquot * DILUTION
    u_hp = math.hypot(hg["uc"], U_DILUTION)
    return {"kv": kv, "ks": ks, "kv_f": kv_f, "ks_f": ks_f, "noise": noise,
            "r_dc": r_dc, "u_dc": dc["uc"], "a_aliquot": a_aliquot, "a_hp": a_hp,
            "u_hp_aliquot": hg["uc"], "u_hp": u_hp, "fit": fit, "cr": cr, "eps": eps,
            "ig": ig}


def zdiff(x1: float, u1: float, x2: float, u2: float) -> float:
    """Normalised difference z with combined STANDARD uncertainties (relative
    u given); the two routes share only the half-life and the clock, whose
    terms are below 0.01 % for Lu-177, so they are taken as uncorrelated."""
    return (x1 - x2) / math.hypot(u1 * x1, u2 * x2)


def main() -> None:
    rep = Report()
    r = readings()
    rep.line("One Lu-177 vial, two instruments (synthetic teaching world)")
    rep.kv("true activity in the vial", A_TRUE, ".4e", "Bq")
    rep.kv("K Lu-177, vial on the short holder", r["kv"], ".4f", "pA/MBq")
    rep.kv("K Lu-177, vial on the tall holder (setting)", r["ks"], ".4f", "pA/MBq")
    rep.kv("K tall / K short, Lu-177", r["ks"] / r["kv"], ".4f")
    rep.kv("K tall / K short, F-18", r["ks_f"] / r["kv_f"], ".4f")
    rep.kv("K F-18, vial, tall / short", f"{r['ks_f']:.4f} / {r['kv_f']:.4f}", "s", "pA/MBq")
    rep.kv("current from the vial", r["kv"] * A_TRUE / 1e6, ".1f", "pA")
    rep.kv("random draw of the readings", r["noise"] * 100, ".3f", "%")
    rep.line()
    rep.kv("dose calibrator reading R", r["r_dc"], ".4e", "Bq")
    rep.kv("  u_c (budget copied from F-18)", r["u_dc"] * 100, ".3f", "%")
    rep.kv("  U = 2 u_c", 2 * r["u_dc"] * 100, ".3f", "%")
    rep.kv("germanium, aliquot A", r["a_aliquot"], ".4e", "Bq")
    rep.kv("  u_c aliquot", r["u_hp_aliquot"] * 100, ".3f", "%")
    rep.kv("germanium, vial = aliquot x 4000", r["a_hp"], ".4e", "Bq")
    rep.kv("  u_c with dilution 0.2 %", r["u_hp"] * 100, ".3f", "%")
    rep.kv("  U = 2 u_c", 2 * r["u_hp"] * 100, ".3f", "%")
    gap = r["r_dc"] / r["a_hp"] - 1
    rep.kv("gap R/A_hp - 1 (base: germanium)", gap * 100, ".2f", "%")
    rep.kv("normalised difference z (standard u)", zdiff(r["r_dc"], r["u_dc"], r["a_hp"], r["u_hp"]), ".2f")
    rep.line()

    rep.line("Suspects, each changed alone: new gap (base: germanium)")
    rows = []
    # 1 efficiency at 208 keV: use the true curve instead of the fit
    eps_t = k.eps_true(hp.E2)
    a_hp1 = r["a_hp"] * r["eps"] / eps_t
    rows.append(["eps(208) fit -> true", (r["r_dc"] / a_hp1 - 1) * 100])
    # 2 Lu-177m adds counts at 208 keV: remove its share
    lp, li = c.lam_s("Lu-177"), c.lam_s("Lu-177m")
    rho = m.ratio_after(RATIO_T0, lp, li, DAYS_AFTER_EOB * 86400.0)
    i_m = c.gamma_I("Lu-177m", hp.E2)
    share = rho * i_m / (rho * i_m + r["ig"])
    a_hp2 = r["a_hp"] * (1 - share)
    rows.append(["Lu-177m share of 208 keV removed", (r["r_dc"] / a_hp2 - 1) * 100])
    # 3 the isomer's current in the chamber (the synthetic reading holds none)
    k_ratio = lc.k_isomer() / lc.k_resp("Lu-177")
    rows.append(["Lu-177m current taken off the reading",
                 (r["r_dc"] / (1 + rho * k_ratio) / r["a_hp"] - 1) * 100])
    # 4 dead time: one budget step (0.2 %) in the direction of the gap
    rows.append(["dead time +0.2 % on germanium", (r["r_dc"] / (r["a_hp"] / 1.002) - 1) * 100])
    # 5 dilution off by 0.2 %
    rows.append(["dilution -0.2 %", (r["r_dc"] / (r["a_hp"] * 0.998) - 1) * 100])
    # 6 clock: 5 minutes between the two reference times
    dt = 300.0
    rows.append(["5 min clock offset", (r["r_dc"] * math.exp(lp * dt) / r["a_hp"] - 1) * 100])
    # 7 recombination: the current of 2 GBq of Lu-177 equals that of
    #   a_eq GBq of F-18, the nuclide for which Z_rec is stated
    a_eq = A_TRUE / 1e9 * r["kv"] / lc.k_resp("F-18")
    eta = m.collection_efficiency(a_eq, c.t30("saturation")["a_s_GBq"])
    rows.append(["recombination corrected", (r["r_dc"] / eta / r["a_hp"] - 1) * 100])
    # 8 the place: setting made on the tall holder, vial read on the short one
    c_geo = r["ks"] / r["kv"]
    rows.append(["height factor K_tall/K_short", (r["r_dc"] * c_geo / r["a_hp"] - 1) * 100])
    rep.table(["suspect", "gap %"], rows, ["s", ".2f"])
    fa = ["بازده $208\\ \\mathrm{keV}$ از منحنی درست، نه برازش",
          "سهم ایزومر از قله $208\\ \\mathrm{keV}$ کم شد",
          "سهم ایزومر از جریان دزکالیبراتور کم شد",
          "زمان مرده آشکارساز ژرمانیم $0.2$ درصد بیشتر",
          "ضریب رقیق‌سازی $0.2$ درصد کمتر",
          "ساعت دو دستگاه $5$ دقیقه اختلاف",
          "بازترکیب یون‌ها جبران شد",
          "جای ویال در چاهک: ضرب در نسبت دو پاسخ، $1.090$"]
    gen = ["<!-- GENERATED by companion/ch30/puzzle.py; do not edit. -->", "",
           "| علت احتمالی، تنها تغییر | اختلاف پس از تغییر (درصد، بر پایه نتیجه آشکارساز ژرمانیم) |",
           "|:-----|--:|",
           f"| بی تغییر؛ دو نتیجه نخست | [{gap * 100:.2f}]{{.ltr}} |"]
    for name, (_, g) in zip(fa, rows):
        gen.append(f"| {name} | [{g:.2f}]{{.ltr}} |")
    gen += ["", ": هر علت احتمالی به‌تنهایی تغییر داده شد و اختلاف خوانش دزکالیبراتور از نتیجه آشکارساز ژرمانیم "
            "دوباره حساب شد. اندازه هر تغییر را ما انتخاب کرده‌ایم. نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch30-suspects}"]
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "chapters", "30",
                           "_30-gen-puzzle.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(gen) + "\n")
    rep.kv("isomer share of the 208 keV rate", share * 100, ".3f", "%")
    rep.kv("Lu-177m/Lu-177 at 7 d", rho, ".3e")
    rep.kv("K isomer / K Lu-177 (gamma lines)", k_ratio, ".2f")
    rep.kv("isomer share of the chamber current", rho * k_ratio / (1 + rho * k_ratio) * 100, ".3f", "%")
    rep.kv("F-18 activity of equal current", a_eq * 1000, ".1f", "MBq")
    rep.kv("collection efficiency at that current", eta, ".6f")
    rep.line()

    rep.line("Completed budget of the dose calibrator")
    a_dc = r["r_dc"] * c_geo
    u_dc2 = math.hypot(r["u_dc"], U_CGEO)
    rep.kv("C_geo = K_tall / K_short", c_geo, ".4f")
    rep.kv("u(C_geo) (teaching)", U_CGEO * 100, ".1f", "%")
    rep.kv("A_dc = R C_geo", a_dc, ".4e", "Bq")
    rep.kv("  u_c", u_dc2 * 100, ".3f", "%")
    rep.kv("  U = 2 u_c", 2 * u_dc2 * 100, ".3f", "%")
    rep.kv("gap A_dc/A_hp - 1", (a_dc / r["a_hp"] - 1) * 100, ".2f", "%")
    rep.kv("normalised difference z", zdiff(a_dc, u_dc2, r["a_hp"], r["u_hp"]), ".2f")
    rep.kv("A_dc / A_true - 1", (a_dc / A_TRUE - 1) * 100, ".2f", "%")
    rep.kv("A_hp / A_true - 1", (r["a_hp"] / A_TRUE - 1) * 100, ".2f", "%")
    rep.save(SAVE)

    rows = [[1, r["r_dc"] / 1e9, 2 * r["u_dc"] * r["r_dc"] / 1e9],
            [2, r["a_hp"] / 1e9, 2 * r["u_hp"] * r["a_hp"] / 1e9],
            [3, a_dc / 1e9, 2 * u_dc2 * a_dc / 1e9]]
    c.csv("puzzle", ["case", "A", "U"], rows)


if __name__ == "__main__":
    main()
