"""Chapter 30 hand-over: assay budget totals, detection limits for the campus
products and the impurity fraction versus shelf time, written to
expected/handover.json (dotted keys, each {value, unit, note, tag, source,
retrieved}, D-929; the tag is authored per key, never inferred) and the printed
table chapters/30/_30-gen-handover.qmd.

    python companion/ch30/handover.py
"""
import json
import math
import os

import common as c
import calib as k
import model
from homayoun.chapters import load


RETRIEVED = "2026-12-03"
# CONVENTION (D-929, one per chapter): every Chapter 30 key is computed by this
# program from register and evaluated data, never retrieved from an outside
# document, so `retrieved` is the computation date of this hand-over file, the
# same string for all keys. tests/test_ch30_writer.py states and checks it.
M, C = "m", "c"          # tags used here; the tag is authored per key below


def limits():
    """One dict per impurity; every number the notes quote is computed here
    from the same variables as the limit itself (D-929(b))."""
    li = c.t30("limits_inputs")
    lp = c.t30("limits_products")
    fit = k.fit_efficiency(k.calibration_record())
    out = {}
    cases = {"Mo-99": (739.5, "Tc-99m", lp["tc99m_aliquot_MBq"]),
             "Ge-68": (1077.34, "Ga-68", lp["ga68_at_elution_MBq"]),
             "Lu-177m": (378.5, "Lu-177", lp["lu177_aliquot_MBq"])}
    for imp, (e, prod, a_mbq) in cases.items():
        i = c.gamma_I(imp if imp != "Ge-68" else "Ga-68", e) if imp != "Lu-177m" else \
            c.gamma_I("Lu-177m", e)
        t = li["count_s"][imp]
        eps, u_eps = k.eps_fit(fit, e)
        tpb = 1.0
        if imp == "Mo-99":
            tpb = model.lead_transmission(e, lp["pb_mm"])
            eps *= tpb
        fw = k.fwhm_hpge(e)
        b = model.background_counts(k.background_rate, e, fw, li["window_fwhm_factor"], t)
        _, lc, ld = model.currie(b, lp["sideband_ratio"], li["k_alpha"], li["k_beta"])
        a_d = model.activity_limit(ld, eps, i, t)
        # the book already holds the cost of the window-complete definition
        # (l_e_window.py): the Gaussian area inside the window is erf(w sqrt(ln 2))
        frac = math.erf(li["window_fwhm_factor"] * math.sqrt(math.log(2.0)))
        a_d_frac = model.activity_limit(ld, eps * frac, i, t)
        out[imp] = {"a_d": a_d, "ratio": a_d / (a_mbq * 1e6), "t": t, "e": e, "a_mbq": a_mbq,
                    "prod": prod, "i": i, "eps": eps, "u_eps": u_eps, "tpb": tpb, "fw": fw,
                    "b": b, "lc": lc, "ld": ld, "frac": frac, "a_d_frac": a_d_frac,
                    "pb_mm": lp["pb_mm"], "win": li["window_fwhm_factor"],
                    "rho_sb": lp["sideband_ratio"], "k_a": li["k_alpha"], "k_b": li["k_beta"]}
        if imp == "Ge-68":
            # the product Ga-68 emits the same 1077 keV line (l_e_mda.py)
            lam = math.log(2) / c.data.half_life("Ga-68", "h")
            a_p0 = a_mbq * 1e6
            out[imp]["wait_h"] = lp["ge68_wait_h"]
            out[imp]["remnant_over_ad"] = a_p0 * math.exp(-lam * lp["ge68_wait_h"]) / a_d
            out[imp]["t_one_ad_h"] = math.log(a_p0 / a_d) / lam
    return out


def assay_totals():
    dc_rows = k.dc_budget("F-18")
    dc = k.combine(dc_rows)
    fit = k.fit_efficiency(k.calibration_record())
    # one definition: the lesson's synthetic 208.37 keV record (true efficiency,
    # Poisson draw), so the published net area is the printed N and u(N)
    import l_h_hpge
    e, nuc = l_h_hpge.E2, "Lu-177"
    i = c.gamma_I(nuc, e)
    cr = l_h_hpge.count_record(fit)
    n = cr["net"]
    ui = 0.04 / 10.41
    hp_rows = k.hpge_budget(fit, e, n, cr["u"], (e, i, ui), c.lam_s(nuc), 0.0, cr["t"])
    hp = k.combine(hp_rows)
    return dc, hp, n, {"dc_rows": dc_rows, "hp_rows": hp_rows, "cr": cr, "e": e, "i": i,
                       "ui": ui, "fit": fit}


def _inputs(rows):
    return "; ".join(f"{r['key']} {r['cu'] * 100:.3g} % ({r['cls']})" for r in rows)


def _cls(rows, cls):
    return ", ".join(r["key"] for r in rows if r["cls"] == cls)


def main():
    d = {}

    def put(key, value, unit, note, tag, source):
        assert note and source and RETRIEVED and tag in ("a", "b", "c", "m")
        d[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                  "source": source, "retrieved": RETRIEVED}

    dc, hp, n, x = assay_totals()
    cr, ui = x["cr"], x["ui"]
    ai = c.t30("assay_inputs")
    hi = c.t30("hpge_assay_inputs")
    cal = c.t30("calibration_set")
    kdc, khp = dc["U"] / dc["uc"], hp["U"] / hp["uc"]
    e, i = x["e"], x["i"]
    dc_src = "Chapter 30 model (calib.dc_budget, handover.py); inputs: register ch30.assay_inputs"
    hp_src = ("Chapter 30 model (calib.hpge_budget, handover.py); inputs: register ch30.hpge_assay_inputs, "
              "ch30.calibration_set, ch30.hpge; ENSDF emission probability")
    dc_in = (f"relative contributions c_i u_i of the seven inputs (base: the assay result itself): "
             f"{_inputs(x['dc_rows'])}; readings n = {ai['readings']}, decay-correction timing "
             f"{ai['timing_s']:g} s on the F-18 half-life; independent inputs combined in quadrature")
    hp_in = (f"{e:g} keV line of Lu-177, I = {i * 100:.4g} % (u = {ui * 100:.3g} % of I), "
             f"live time {cr['t']:g} s, N = {n:.0f} counts; relative contributions c_i u_i of the inputs "
             f"(base: the assay result itself): {_inputs(x['hp_rows'])}; the efficiency term is the "
             f"degree-{x['fit']['deg']} fit with its own covariance, one number here")
    for tg, r, what, base, src, rows in (
            ("dc", dc, "dose-calibrator assay of F-18", dc_in, dc_src, x["dc_rows"]),
            ("hpge", hp, "HPGe assay of the Lu-177 208.37 keV line", hp_in, hp_src, x["hp_rows"])):
        kk = r["U"] / r["uc"]
        tail = ("; computed (tag m); every input is a teaching value (tag c) except the decay constant "
                "and, for HPGe, the emission probability (tag a): this is the arithmetic of assumed "
                "uncertainties, not the uncertainty of a real instrument")
        put(f"assay.{tg}.u_c_rel", r["uc"], "-",
            f"relative combined standard uncertainty, {what}; {base}{tail}", M, src)
        put(f"assay.{tg}.U_rel", r["U"], "-",
            f"relative expanded uncertainty U = k u_c with k = {kk:g} (coverage factor of the book's "
            f"combine(), U/u_c computed from the two keys), {what}; base: the assay result itself; "
            f"{base}{tail}", M, src)
        put(f"assay.{tg}.random_rel", r["random"], "-",
            f"random subtotal (Chapter 17 rule) of {what}, in quadrature over: "
            f"{_cls(rows, 'random')}; base: the assay result itself; computed (tag m); inputs tag c", M, src)
        put(f"assay.{tg}.systematic_rel", r["systematic"], "-",
            f"systematic-of-unknown-sign subtotal of {what}, in quadrature over: "
            f"{_cls(rows, 'systematic')}; base: the assay result itself; computed (tag m); inputs tag c "
            f"(and tag a for the decay constant and, for HPGe, the emission probability)", M, src)
    put("assay.hpge.net_counts", n, "counts",
        f"net peak area N = G - (B1 + B2)/2 of a SYNTHETIC count record of the Lu-177 {e:g} keV line, "
        f"not a measurement: gross G = {cr['G']:.0f}, side windows B1 = {cr['B1']:.0f} and "
        f"B2 = {cr['B2']:.0f}, live time {cr['t']:g} s, expected background in the window {cr['B']:.1f}, "
        f"true efficiency {cr['eps_true']:.5g} (teaching curve, tag c) x I = {cr['I'] * 100:.3g} % x "
        f"source {hi['source_a_Bq']:.3g} Bq (tag c), Poisson draw with a fixed seed; u(N) = {cr['u']:.1f} "
        f"is the random term of the budget; computed (tag m)",
        M, "Chapter 30 model (l_h_hpge.count_record); inputs: register ch30.hpge, "
           "ch30.hpge_assay_inputs, ch30.background")
    for imp, r in limits().items():
        pre = (f"Currie detection limit L_D = {r['ld']:.3f} counts (L_C = {r['lc']:.3f}; k_alpha = "
               f"{r['k_a']:g}, k_beta = {r['k_b']:g}; expected background {r['b']:.2f} counts in a "
               f"{r['win']:g} FWHM window of {r['fw']:.3f} keV; sideband ratio {r['rho_sb']:g}) on the "
               f"{r['e']} keV line, I = {r['i'] * 100:.3g} %, live time {r['t']:.0f} s, peak efficiency "
               f"{r['eps']:.5g}")
        if imp == "Mo-99":
            pre += (f" (fit x lead transmission {r['tpb']:.4f} for {r['pb_mm']:g} mm Pb)")
        loose = (f"; LOOSENESS: published with area fraction 1 inside the window (window-complete "
                 f"definition), a LOWER bound on the limit: the Gaussian area inside {r['win']:g} FWHM "
                 f"is {r['frac']:.5f}, and with it A_D would be {r['a_d_frac']:.4g} Bq "
                 f"({(r['a_d_frac'] / r['a_d'] - 1) * 100:+.2f} % on the published value, "
                 f"l_e_window.py); the efficiency fit uncertainty {r['u_eps'] * 100:.2g} % is not "
                 f"propagated into the limit")
        src = ("Chapter 30 model (handover.limits, Currie L_D; l_e_mda.py); inputs: register ch30.limits_inputs, "
               "ch30.limits_products, ch30.background, ch30.hpge; ENSDF line data")
        ge = ""
        if imp == "Ge-68":
            ge = (f"; the line belongs to the daughter Ga-68, so A_D is in Bq of Ga-68 decays and equals "
                  f"the Ge-68 activity only at secular equilibrium; the product's own Ga-68 uses the same "
                  f"line: after the register wait of {r['wait_h']:g} h it is still "
                  f"{r['remnant_over_ad']:.3g} x A_D, and it falls to A_D only {r['t_one_ad_h']:.1f} h "
                  f"after elution (l_e_mda.py)")
        tail = ("; computed (tag m); inputs: counting time, window, background continuum, efficiency curve, "
                "k values and product activity tag c (teaching values), emission probability and "
                "half-lives tag a; a teaching result, not an acceptance limit")
        put(f"limit.{imp}.A_D_Bq", r["a_d"], "Bq", f"A_D = L_D / (eps I t): {pre}{loose}{ge}{tail}", M, src)
        put(f"limit.{imp}.ratio_to_product", r["ratio"], "-",
            f"A_D / product activity in the counted portion ({r['a_mbq']:g} MBq of {r['prod']}"
            + (" at elution" if imp == "Ge-68" else "") + f"): ratio of ACTIVITIES, not share of total; "
            f"base: the {r['prod']} activity in the counted portion, a teaching value (tag c); "
            f"inherits the looseness of A_D (the window-complete definition, a lower bound: "
            f"{(r['a_d_frac'] / r['a_d'] - 1) * 100:+.2f} % with the area fraction){ge}{tail}", M, src)
    m4 = load(4, "model")
    mo_t = c.t30("shelf_times")
    mo_b = 0.8764
    mo_x0 = c.t30("mo99_eluate")["x_e"]
    cases = [("Mo-99", "Tc-99m", "h", mo_b, mo_x0, mo_t["tc99m_h"],
              "register ch30.mo99_eluate (x_e)", "elution"),
             ("Ge-68", "Ga-68", "h", 1.0, c.data.reg("gen_ge68.breakthrough_teaching"), mo_t["ga68_h"],
              "register gen_ge68.breakthrough_teaching (Chapter 4)", "elution"),
             ("Lu-177m", "Lu-177", "d", 0.227, c.data.reg("chains04.lu177m_ratio_eob"), mo_t["lu177_d"],
              "register chains04.lu177m_ratio_eob (Chapter 4)", "EOB")]
    for imp, prod, unit, b, x0, times, x0src, ref in cases:
        lp_ = math.log(2) / c.data.half_life(prod, unit)
        li_ = math.log(2) / c.data.half_life(imp, unit)
        hl = (f"half-lives {c.data.half_life(imp, unit):.6g} {unit} ({imp}) and "
              f"{c.data.half_life(prod, unit):.6g} {unit} ({prod}), evaluated (tag a)")
        for t in times:
            rho = float(model.mo_tc_ratio(x0, li_, lp_, b, t))
            fac = rho / x0
            basis = (f"A({imp})/A({prod}) at {t:g} {unit} after {ref}; Chapter 4 regrowth formula with "
                     f"parent-to-daughter feed fraction b = {b:g}, {hl}; starting ratio x0 = {x0:.3g} "
                     f"at {ref} is a teaching value (tag c, {x0src}, not a label value and not a limit); "
                     f"growth factor ratio(t)/x0 = {fac:.4g}")
            if t == 0:
                put(f"impurity.{imp}.ratio.t{t:g}{unit}", rho, "-",
                    f"A({imp})/A({prod}) at the reference time ({ref}): this is the teaching starting "
                    f"ratio x0 itself, an assumption of the book reappearing unchanged (tag c), "
                    f"not a computed result; {x0src}; base: the {prod} activity at that time", C, x0src)
            else:
                put(f"impurity.{imp}.ratio.t{t:g}{unit}", rho, "-",
                    f"{basis}; computed (tag m): its LEVEL rests on the assumed x0 (tag c), only the "
                    f"growth factor is physics", M,
                    f"Chapter 30 model (model.mo_tc_ratio, Chapter 4 regrowth formula); inputs: {x0src}, "
                    f"evaluated half-lives")
            put(f"impurity.{imp}.share.t{t:g}{unit}", model.share_from_ratio(rho), "-",
                f"A({imp})/(A({imp})+A({prod})) at {t:g} {unit} after {ref}: share of total activity, "
                f"x/(1+x) of the ratio at the same time; {basis}; computed (tag m), rests on the "
                f"assumed x0 (tag c)", M,
                f"Chapter 30 model (model.share_from_ratio on mo_tc_ratio); inputs: {x0src}, "
                f"evaluated half-lives")
    path = os.path.join(c.HERE, "expected", "handover.json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump({"ch30": d}, f, indent=1, ensure_ascii=False)
        f.write("\n")
    write_table(d)
    print(f"{len(d)} keys written to {path}")
    for kk, v in d.items():
        if kk.startswith(("assay", "limit")):
            print(f"{kk:34s} {v['value']:.5g} {v['unit']}")


def brk(s):
    """Allow a line break after . and _ in a long key (zero-width space)."""
    z = chr(0x200B)
    return s.replace(".", "." + z).replace("_", "_" + z)


def short_source(s):
    """First part of the source, cut at the first ";" that is not inside a bracket."""
    depth = 0
    for i, ch in enumerate(s):
        depth += (ch == "(") - (ch == ")")
        if ch == ";" and depth == 0:
            return s[:i]
    return s


def fmt(v):
    return f"{v:.4g}" if 1e-3 <= abs(v) < 1e6 else f"{v:.3e}"


def write_table(dct):
    """Printed hand-over table (D-929): key, value, unit, tag and source in
    their own columns, generated from the same dict as the JSON."""
    nl = chr(10)
    tagfa = {"a": "(الف)", "b": "(ب)", "c": "(ج)", "m": "(م)"}
    rows = ["| کلید | مقدار | یکا | برچسب | منبع |",
            "|:----------------------|-------:|:-----|:--:|:-----------------|"]
    for kk, v in dct.items():
        src = short_source(v["source"])
        rows.append(f"| [{brk(kk)}]{{.ltr}} | [{fmt(v['value'])}]{{.ltr}} | [{v['unit']}]{{.ltr}} "
                    f"| {tagfa[v['tag']]} | [{brk(src)}]{{.ltr}} |")
    n_tag = {t: sum(1 for v in dct.values() if v["tag"] == t) for t in "abcm"}
    txt = ("<!-- GENERATED by companion/ch30/handover.py; do not edit. -->" + nl + nl
           + nl.join(rows) + nl + nl
           + ": کلیدهای تحویلی فصل ۳۰ با برچسب و منبع هر مقدار. برچسب (الف) داده ارزیابی‌شده "
           f"({n_tag['a']} کلید)، (ب) محک ([benchmark]{{.ltr}}) یا مرجع چاپ‌شده ({n_tag['b']} کلید)، (ج) فرض آموزشی "
           f"کتاب ({n_tag['c']} کلید) و (م) کمیت محاسبه‌شده این کتاب ({n_tag['m']} کلید) است. هیچ "
           "کلیدی محک یا داده ارزیابی‌شده خالص نیست: هر عدد با برنامه‌های این فصل از ورودی‌های "
           "(ج) و (الف) ساخته می‌شود و برچسب (م) به ورودی‌ها اشاره می‌کند؛ کمیتی که به ورودی (ج) تکیه "
           "دارد (زمان شمارش، زمینه، عدم قطعیت‌های فرضی، نسبت اولیه ناخالصی) برچسب (ب) نمی‌گیرد. "
           "نسبت‌های لحظه مرجع ناخالصی، که خود فرض آموزشی‌اند، برچسب (ج) دارند. برچسب را نویسنده هر مقدار جدا می‌نویسد. "
           "یادداشت پایه، منبع کامل و تاریخ محاسبه در [handover.json]{.ltr} است. "
           "{#tbl-ch30-handover-keys}" + nl)
    with open(os.path.join(c.HERE, "..", "..", "chapters", "30", "_30-gen-handover.qmd"), "w",
              encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
