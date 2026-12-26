"""Chapter 25 hand-over to Chapters 26, 27, 31 and 32 (read by name).

Keys: route . nuclide . flux basis . state . quantity
  route   lu_direct | lu_yb | i131_te | cu_ng | cu_np | mo_ng | opt
  flux    phi_th_trap (n v0, Ch 10 trap volume average, ANL BOL) |
          phi_th_core (core fuel average) | phi_fast_core (ANL group 1)
  state   eob (end of bombardment) | delivery (EOB + cooling + shipping; the
          delay is in the note and in the printed row, NOT in the key name) |
          rate | basis (the target the activity refers to)

BASIS (D-908: one quantity, one owner). Every activity key is for THE WHOLE
TARGET named by its route's `basis.target_mass_mg`, `basis.t_irr_d` (and
`basis.theta_*` where the target is enriched), at the state in the key. It is
NOT per gram and NOT per capsule. A consumer that scales to another target
mass must read these keys by name and divide, and must never keep its own copy.

Every entry carries value, unit, note, tag (a|b|c|m; D-936), source and retrieved.
Writes expected/handover.txt and expected/handover.json and the generated
table chapters/25/_25-gen-handover.qmd.
Use:  import handover; handover.load()["lu_direct.Lu-177.phi_th_trap.eob.A_GBq"]
"""
from __future__ import annotations

import json
import math
import os

import common as c
from common import m, data
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch25", "expected", "handover.json")
RETRIEVED = "2026-12-11"
FLUX10 = ("Ch 10 hand-over anl.bol.phi_th.trap_vol_avg via common.pos "
          "(ANL benchmark, BOL)")


# [start: build]
def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source="Chapter 25 model"):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": tag, "source": source, "retrieved": RETRIEVED}

    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * c.HOUR
    del_h = dv["cool_h"] + dv["ship_h"]
    after = (f"EOB + {dv['cool_h']:g} h cooling + {dv['ship_h']:g} h shipping "
             f"= {del_h:g} h after EOB (teaching times, tag c)")
    whole = "whole target (not per gram, not per capsule)"

    def basis(r, mass_mg, t_d, what, extra=None):
        put(f"{r}.basis.target_mass_mg", mass_mg, "mg",
            f"mass of {what} to which every activity key of this route refers",
            "c", "register ch25 (teaching value)")
        put(f"{r}.basis.t_irr_d", t_d, "d",
            "irradiation time to which every activity key of this route refers",
            "c", "register ch25 (teaching value)")
        for k, (v, txt) in (extra or {}).items():
            put(f"{r}.basis.{k}", v, "atom fraction", txt, "c",
                "register ch25 (teaching value, enrichment is a given)")

    # ---- Lu-177 direct, trap
    sc = c.lu_direct()
    a = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    nd = net.advance(n, t_del, False)
    lam = sc["lam177"]
    r = "lu_direct.Lu-177.phi_th_trap"
    basis(r, sc["mass_mg"], sc["t_irr"] / c.DAY, "element Lu",
          {"theta_Lu176": (sc["theta176"], "atom fraction of Lu-176 in the Lu target")})
    put(f"{r}.rate.R_capture_Lu176", sc["r176"], "1/s",
        "per Lu-176 atom: g sigma0 phi_th + I0 phi_th/f, Westcott g(311.15 K) "
        "rebuilt from resonances (Ch 6); COMPUTED, not benchmark: cross-section "
        "inputs (Atlas via PM2012, tag a); phi_th is the Ch 10 key (tag c: the ANL "
        "phi2 (b) converted with f = 23); f = 23 +/- 3 is the volume mean of the "
        "water-filled trap from the book's Monte Carlo (Ch 17, tag m; register A-100); "
        "a target lowers f; the rate is the result (m)", "m",
        "computed: Ch 6 data (Atlas via PM2012, tag a) x " + FLUX10
        + "; f from register A-100 (Ch 17 Monte Carlo, m); the rate is computed (m)")
    put(f"{r}.rate.burn_Lu177", sc["burn"], "1/s",
        "per Lu-177 atom: sigma(Lu-177) phi_th, sigma 1000 b is tag c, no source (U-240); the input is (c), the rate is computed (m)",
        "m", "teaching value (U-240) + " + FLUX10)
    put(f"{r}.eob.A_GBq", n[2] * lam / 1e9, "GBq",
        f"Lu-177 activity of the {whole}, 10 mg element Lu with 60 % Lu-176, "
        "7 d, at end of irradiation; four-node network with burn-out, "
        "Lu-176 depletion and Lu-175 ingrowth; " + FLUX10)
    put(f"{r}.delivery.A_GBq", nd[2] * lam / 1e9, "GBq",
        f"Lu-177 activity of the {whole} at delivery: {after}; the 177m to 177 "
        "IT feed is included")
    left = ("activity / mass of the lutetium that is still lutetium at that "
            "moment (Lu-175 + Lu-176 + Lu-177 + Lu-177m, real nuclide masses; "
            "Hf-177 from decay and Hf-178 after burn-out are not lutetium)")
    put(f"{r}.eob.SA_GBq_per_mg_Lu", c.sa_lu_left(n), "GBq/mg",
        f"specific activity of the element at EOB: {left}; "
        f"{c.lu_left(n)['mass_mg']:.2f} mg of the 10 mg are left")
    put(f"{r}.eob.SA_GBq_per_mg_Lu_initial", n[2] * lam / 1e9 / sc["mass_mg"],
        "GBq/mg", "activity at EOB per mg of the lutetium of the FRESH target; not "
        "the specific activity of the product; it scales the activity with the "
        "target mass (until 2026-12-23 this number stood under SA_GBq_per_mg_Lu)")
    put(f"{r}.delivery.SA_GBq_per_mg_Lu", c.sa_lu_left(nd), "GBq/mg",
        f"specific activity of the element at delivery ({after}): {left}")
    simple = 1 - math.exp(-sc["r176"] * sc["t_irr"])
    put(f"{r}.eob.Lu176_consumed", 1 - n[1] / a["n176"], "fraction",
        "four-node network value: 1 - n176(EOB)/n176(0), where Lu-175 capture "
        f"refills Lu-176; the single-nuclide 1 - exp(-R t) gives {simple:.4f}")
    put(f"{r}.eob.ratio_177m_177", n[3] * sc["lam177m"] / (n[2] * lam), "ratio",
        "A(177m)/A(177) at EOB; the isomer branch is calibrated to the Ch 4 value "
        "(it is a calibration, not an independent datum; U-241)")
    put(f"{r}.delivery.ratio_177m_177", nd[3] * sc["lam177m"] / (nd[2] * lam),
        "ratio", f"A(177m)/A(177) at delivery: {after}; the isomer branch is calibrated to "
        "the Ch 4 value (a calibration, not an independent datum; U-241)")
    # ---- Lu-177 via Yb-176
    sy = c.yb_scenario()
    ay = c.yb_atoms(sy)
    ny = c.yb_network(sy).advance([ay["n176"], 0, 0, ay["n174"], 0, 0],
                                  sy["t_irr"], True)
    r = "lu_yb.Lu-177.phi_th_trap"
    basis(r, sy["mass_mg"], sy["t_irr"] / c.DAY, "element Yb",
          {"theta_Yb176": (sy["th176"], "atom fraction of Yb-176 in the Yb target")})
    put(f"{r}.eob.A_GBq", ny[2] * lam / 1e9, "GBq",
        f"Lu-177 activity of the {whole} at EOB, 1 g Yb with 97 % Yb-176, 7 d, "
        "no carrier removal modelled; rests on the Yb atomic weight, "
        "sigma(Yb-174) and T1/2(Yb-175), recalled and not re-read (U-243); "
        + FLUX10, "m", "teaching target + recalled data (U-243)")
    put(f"{r}.eob.SA_over_SAfree", c.sa_ratio_yb(ny),
        "ratio", "SA / carrier-free SA at EOB; Lu-175 from Yb-175 is the carrier; "
        "mass from the real masses of Lu-177 and Lu-175; sigma(Yb-174) and T1/2(Yb-175) recalled (U-243)", "m",
        "teaching target + recalled data (U-243)")
    # ---- I-131
    st = c.te_scenario()
    nt = c.te_network(st).advance([c.te_atoms(st), 0, 0, 0], st["t_irr"], True)
    r = "i131_te.I-131.phi_th_trap"
    basis(r, st["teo2_g"] * 1e3, st["t_irr"] / c.DAY, "TeO2 (natural Te)")
    put(f"{r}.eob.A_GBq", nt[3] * st["lam_i"] / 1e9, "GBq",
        f"I-131 activity of the {whole} at EOB, 1 g natural TeO2, 5 d, Te-130 "
        "Westcott g = 1.001 (tabulated); sigma(I-131) 80 b recalled (U-244); "
        + FLUX10, "m", "teaching target + recalled data (U-244)")
    # ---- Cu-64
    cu = c.cu_scenario("trap")
    n63 = cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu") * data.abundance("Cu-63")
    ncu = float(m.two_step(n63, cu["r63"], cu["r63"], cu["lam64"], cu["t_irr"]))
    r = "cu_ng.Cu-64.phi_th_trap"
    basis(r, cu["cu_mg"], cu["t_irr"] / c.DAY, "natural Cu")
    put(f"{r}.eob.A_GBq", ncu * cu["lam64"] / 1e9, "GBq",
        f"Cu-64 activity of the {whole} at EOB, 100 mg natural Cu, 2 d; " + FLUX10)
    put(f"{r}.eob.SA_over_SAfree",
        ncu * cu["lam64"] / 1e9 / cu["cu_mg"] / c.sa_free_gbq_per_mg("Cu-64"),
        "ratio", "SA / carrier-free SA at EOB; carrier-added: all Cu atoms")
    cc = c.cu_scenario("core")
    nz = cc["zn_mg"] * 1e-3 * c.NA / m.element_weight("Zn") * data.abundance("Zn-64")
    nnp = float(m.two_step(nz, cc["r_np"], cc["r_np"], cc["lam64"], cc["t_irr"]))
    r = "cu_np.Cu-64.phi_fast_core"
    basis(r, cc["zn_mg"], cc["t_irr"] / c.DAY, "natural Zn")
    put(f"{r}.eob.A_GBq", nnp * cc["lam64"] / 1e9, "GBq",
        f"Cu-64 activity of the {whole} at EOB, 1 g natural Zn, 2 d, ANL group-1 "
        "flux, Zn-64(n,p) 38.15 mb is a fission-spectrum average (Ch 6, teaching "
        "only); UPPER BOUND (no trap fast flux is published; U-245); Zn atomic "
        "weight recalled (U-243)", "m", "teaching value (U-245) + recalled Zn weight")
    # ---- Mo-99
    mo = data.reg("ch25.mo_target")
    mo_mg = float(mo["mass_g"]) * 1e3
    mo_t = float(mo["t_irr_d"]) * c.DAY
    r98 = c.r_ng("Mo-98")
    lm = m.lam("Mo-99")
    n98 = mo_mg * 1e-3 * c.NA / m.element_weight("Mo") * data.abundance("Mo-98")
    nm = float(m.two_step(n98, r98, r98, lm, mo_t))
    r = "mo_ng.Mo-99.phi_th_trap"
    basis(r, mo_mg, mo["t_irr_d"], "natural Mo")
    put(f"{r}.eob.A_GBq", nm * lm / 1e9, "GBq",
        f"Mo-99 activity of the {whole} at EOB, 5 g natural Mo, 7 d; Mo-98 "
        "Westcott g = 1.001 (tabulated); " + FLUX10)
    put(f"{r}.eob.SA_over_SAfree",
        nm * lm / 1e9 / mo_mg / c.sa_free_gbq_per_mg("Mo-99"), "ratio",
        "SA / carrier-free SA at EOB; carrier-added (n,g), not the fission route; "
        "target depletion included, Mo-98 g = 1.001 (thermal share 0.437 of R)")
    # ---- optimum irradiation time (max A/(T+tau), tau = 1 d)
    from l_g_opt import species, make_activity
    tau = float(dv["turnaround_d"]) * c.DAY
    for name, (p, b, aa, ll) in species():
        tt, _ = m.optimum_rate(make_activity(p, b, aa, ll), tau, 400 * c.DAY)
        put(f"opt.{name}.phi_th_trap.rate.T_star_d", tt / c.DAY, "d",
            f"argmax A_EOB/(T + {dv['turnaround_d']:g} d), burn-out included; "
            "independent of target mass")
    p, b, aa, ll = species()[0][1]
    put("opt.Lu-177.phi_th_trap.eob.t_max_d", m.t_max(b, aa) / c.DAY, "d",
        "t* = ln(a/b)/(a-b), maximum of A at EOB; independent of target mass")
    # D-929(a)/D-936: a tag is authored; the invariant this chapter believes in
    # is enforced here, so a retag against it breaks the build. An assumption
    # the book chooses (c) is exactly the basis block (target mass, irradiation
    # time, enrichment); every other key is a result this book computes (m).
    # No key is read straight from a library (a) or is a published figure (b).
    for k, v in out.items():
        want = "c" if ".basis." in k else "m"
        assert v["tag"] == want, f"{k}: tag {v['tag']}, invariant says {want}"
    return out
# [end: build]


ROUTES = {"lu_direct": "لوتسیم مستقیم", "lu_yb": "لوتسیم از ایتربیم", "i131_te": "ید از تلوریم",
          "cu_ng": "مس (n,γ)", "cu_np": "مس (n,p)", "mo_ng": "مولیبدن (n,γ)", "opt": "زمان بهینه"}
FLUX = {"phi_th_trap": "حرارتی، میانگین حجم تله شار", "phi_th_core": "حرارتی قلب",
        "phi_fast_core": "سریع قلب"}
NAMES = {"target_mass_mg": "جرم هدف", "t_irr_d": "طول تابش",
         "theta_Lu176": "کسر اتمی لوتسیم ۱۷۶", "theta_Yb176": "کسر اتمی ایتربیم ۱۷۶",
         "R_capture_Lu176": "آهنگ گیراندازی هر اتم لوتسیم ۱۷۶",
         "burn_Lu177": "آهنگ سوختن هر اتم لوتسیم ۱۷۷",
         "A_GBq": "فعالیت کل هدف",
         "SA_GBq_per_mg_Lu": "فعالیت ویژه عنصر، در هر میلی‌گرم لوتسیم باقی‌مانده",
         "SA_GBq_per_mg_Lu_initial": "فعالیت در هر میلی‌گرم لوتسیم هدف تازه",
         "Lu176_consumed": "کسر مصرف‌شده لوتسیم ۱۷۶",
         "ratio_177m_177": "نسبت فعالیت لوتسیم ۱۷۷m به ۱۷۷",
         "SA_over_SAfree": "نسبت فعالیت ویژه به سقف بی‌حامل",
         "T_star_d": "$T^{*}$ با $\\tau=1$ روز", "t_max_d": "$t^{*}$، زمان بیشینه فعالیت"}
UNITS = {"atom fraction": "—", "fraction": "—", "ratio": "—"}
TAG = {"a": "(الف)", "b": "(ب)", "c": "(ج)", "m": "(م)"}


def state_label(st: str, dv: dict) -> str:
    if st == "delivery":
        h = dv["cool_h"] + dv["ship_h"]
        return f"تحویل، {c.fa(f'{h:g}')} ساعت بعد"
    return {"eob": "پایان تابش", "rate": "تابش", "basis": "هدف"}[st]


def fmt(x: float) -> str:
    return f"{x:.4g}" if abs(x) >= 1e-3 else f"{x:.4e}"


def num_text(x: float) -> str:
    """Number for the printed table: 5.94e-07 is set as 5.94 x 10^-7."""
    if abs(x) >= 1e-3:
        return f"${x:.4g}$"
    a, b = f"{x:.3e}".split("e")
    return f"${a}\\times10^{{{int(b)}}}$"


def unit_text(u: str) -> str:
    return "—" if u in UNITS else f"[{u}]{{.ltr}}"


def write_table(d: dict) -> None:
    """Generated fragment chapters/25/_25-gen-handover.qmd (D-013)."""
    nl = chr(10)
    dv = data.reg("ch25.delivery")
    rows = ["| مسیر و فراورده | لحظه | کمیت | مقدار | یکا | برچسب |",
            "|---------------|----------|--------------------|---------------|---------|--------|"]
    for k, v in d.items():
        r, nuc, fl, st, q = k.split(".")
        # t_max is the time of the MAXIMUM of the activity, not the optimum T*
        route = "زمان بیشینه" if q == "t_max_d" else ROUTES[r]
        note = " (واسنجی)" if q == "ratio_177m_177" else ""
        rows.append(f"| {route}، [{nuc}]{{.ltr}} | {state_label(st, dv)} | {NAMES[q]}{note} | "
                    f"{num_text(v['value'])} | {unit_text(v['unit'])} | "
                    f"{TAG[v['tag']]} |")
    cnt = {g: sum(1 for v in d.values() if v["tag"] == g) for g in "abcm"}
    assert cnt["a"] == 0 and cnt["b"] == 0, "the text says no (a)/(b)"
    txt = ("<!-- GENERATED by companion/ch25/handover.py; do not edit. -->" + nl + nl
           + nl.join(rows) + nl + nl
           + ": جدول تحویل فصل ۲۵: عددهایی که فصل‌های بعد از این فصل می‌خوانند. "
           "{#tbl-ch25-handover}" + nl + nl
           + "شار همه ردیف‌ها میانگین حجم تله شار است، جز مس $(n,p)$ که شار سریع قلب را دارد. "
           f"برچسب (ج) مقدار فرضی آموزشی است ({c.fa(str(cnt['c']))} ردیف: جرم هدف، طول تابش و غنا) "
           f"و برچسب (م) نتیجه محاسبه همین کتاب ({c.fa(str(cnt['m']))} ردیف)، حتی وقتی ورودی‌اش (ج) باشد. "
           "هیچ مقداری مستقیم از مجموعه‌ای ارزیابی‌شده یا مرجعی منتشرشده خوانده نشده است." + nl)
    path = os.path.join(ROOT, "chapters", "25", "_25-gen-handover.qmd")
    with open(path, "w", encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


def write_compare(d: dict) -> None:
    """Generated fragment chapters/25/_25-gen-compare.qmd (D-013): the four
    columns of the comparison table of lesson i-compare that are copies of
    hand-over values. The index column A/(m T) is NOT here: the lesson divides
    it by hand on purpose (the division is the teaching)."""
    nl = chr(10)
    free_lu = c.sa_free_gbq_per_mg("Lu-177")
    spec = [("لوتسیم مستقیم، {} لوتسیم با ۶۰ درصد لوتسیم ۱۷۶", "lu_direct.Lu-177.phi_th_trap", "opt.Lu-177.phi_th_trap"),
            ("لوتسیم از ایتربیم، {} با ۹۷ درصد ایتربیم ۱۷۶", "lu_yb.Lu-177.phi_th_trap", None),
            ("ید ۱۳۱ از {} اکسید تلوریم", "i131_te.I-131.phi_th_trap", "opt.I-131.phi_th_trap"),
            ("مس ۶۴ (n,γ)، {} مس", "cu_ng.Cu-64.phi_th_trap", "opt.Cu-64.phi_th_trap"),
            ("مس ۶۴ (n,p)، {} فلز روی، شار سریع قلب", "cu_np.Cu-64.phi_fast_core", None),
            ("مولیبدن ۹۹ (n,γ)، {} مولیبدن", "mo_ng.Mo-99.phi_th_trap", "opt.Mo-99.phi_th_trap")]

    def mass(mg):
        return f"[{mg / 1000:g} g]{{.ltr}}" if mg >= 1000 else f"[{mg:g} mg]{{.ltr}}"

    def g4(x):
        if abs(x) >= 1e-3:
            return f"{x:.4g}"
        a, b = f"{x:.2e}".split("e")
        return f"{a}\\times10^{{{int(b)}}}"

    rows = [r"| مسیر و هدف | تابش | $A_\mathrm{EOI}$ (GBq) | $\mathrm{SA}/\mathrm{SA}_\mathrm{free}$ | $T^{*}$ (d) |",
            "|------------------------------|--------|--------------|----------------|----------|"]
    for label, pre, opt in spec:
        mg = d[pre + ".basis.target_mass_mg"]["value"]
        td = d[pre + ".basis.t_irr_d"]["value"]
        if pre.startswith("lu_direct"):
            sa = g4(d[pre + ".eob.SA_GBq_per_mg_Lu"]["value"] / free_lu)
        elif pre + ".eob.SA_over_SAfree" in d:
            sa = g4(d[pre + ".eob.SA_over_SAfree"]["value"])
        else:
            sa = "—"
        ts = f"{d[opt + '.rate.T_star_d']['value']:.2f}" if opt else "—"
        rows.append(f"| {label.format(mass(mg))} | [{td:g} d]{{.ltr}} | "
                    f"${g4(d[pre + '.eob.A_GBq']['value'])}$ | "
                    f"{'$' + sa + '$' if sa != '—' else sa} | "
                    f"{'$' + ts + '$' if ts != '—' else ts} |")
    txt = ("<!-- GENERATED by companion/ch25/handover.py; do not edit. -->" + nl + nl
           + nl.join(rows) + nl + nl
           + ": مقایسه مسیرها با عددهای جدول تحویل (@tbl-ch25-handover). شاخص $A/(mT)$ در این "
           "جدول نیست؛ آن را در درس با دست می‌سازیم. "
           "{#tbl-ch25-i-compare}" + nl)
    path = os.path.join(ROOT, "chapters", "25", "_25-gen-compare.qmd")
    with open(path, "w", encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    write_table(d)
    write_compare(d)
    lines = [f"{k:52s} {v['value']:10.5g} {v['unit']}" for k, v in d.items()]
    with open(JSON.replace(".json", ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
