"""Chapter 39 hand-over (six fields per key, D-929/D-936).  Tags are AUTHORED
per value: m = computed by this book (the note names each input's own tag).
There is no (b) or (c) key: the dispersion coefficients (tag b, Briggs) and every
teaching assumption (A-760 ... A-779) live in the register, never in a key.  Notes that state a basis are built from the computing
variables.  Writes expected/handover.json, handover.txt and
chapters/39/_39-gen-handover.qmd."""
from __future__ import annotations

import json
import math
import os

import numpy as np

import chain as ch
import common as c
from common import Report, ROOT, RETRIEVED, data, m

JSON = os.path.join(c.EXP, "handover.json")
NL = chr(10)


def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag, source="Chapter 39 model"):
        assert note and source and RETRIEVED and tag in ("a", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    net = ch.network()
    hist = c.reg("source_term.history")
    cyc = c.c22().cycle()
    A0 = net.lam * ch.n_shutdown()
    A1 = ch.activity(hist["hold_h"] * 3600.0)
    basis = (f"Chapter 22 ENDF/B-VIII.0 summation network (923 nuclides, tag a), 10 MW with fissions per "
             f"joule from the benchmark (tag b), ANL EOL fission shares (tag b), {int(hist['cycles'])} cycles of "
             f"{cyc['fpd']} full-power days (Chapter 14) separated by {cyc['outage_d']} d (cycle count c)")
    put("inventory.total_activity.shutdown", A0.sum(), "Bq", basis, "m")
    for g in c.GROUPS:
        idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
        put(f"inventory.group.{g}.after_hold", A1[idx].sum(), "Bq",
            f"{g} nuclides, {hist['hold_h']:.0f} h after shutdown (hold time c); " + basis, "m")
    for nm in ("Xe-133", "I-131", "I-133", "Cs-137", "Kr-88"):
        put(f"inventory.{nm}.shutdown", A0[net.index(nm)], "Bq", basis, "m")
    for cat in ("RC1", "RC2"):
        for path in ("vented", "isolated"):
            Q = ch.released_activity(cat, path)
            fr = c.reg("source_term.release_fraction")[cat]
            note = (f"release fractions {fr}, pool DF, hall and filter factors, element share "
                    f"{hist['element_share']} and hold {hist['hold_h']} h: ALL (c), A-765...A-769; published ranges in SRS 53 are quoted in the chapter; "
                    "inventory from the Chapter 39 'm' keys")
            put(f"release.{cat}.{path}.noble_total", Q[[i for i, n in enumerate(net.names)
                                                     if c.group_of(n) == 'noble']].sum(), "Bq", note, "m")
            put(f"release.{cat}.{path}.I-131", Q[net.index("I-131")], "Bq", note, "m")
    R = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")["value"]
    lam = math.log(2.0) / c.ch32("ar41.half_life")["value"]
    hall = c.reg("ar41.hall")
    v = hall["vent_rate_per_h"] / 3600.0
    Qa = m.box_release_rate(R, lam, v)
    put("ar41.release_rate.stack", Qa, "Bq/s",
        f"production {R:.4e} 1/s read from Chapter 32 (section_integrated, tag m there), decay constant "
        f"{lam:.4e} 1/s (Chapter 32, tag a), ventilation {hall['vent_rate_per_h']} per h (c); A = R lam/(lam+v), Q = v A", "m")
    for cls in "CDE":
        cq, u, H = ch.chi_q_at(cls, 500.0, "vented")
        put(f"chi_q.stack.{cls}.500m", cq, "s/m3",
            f"stack 30 m + rise = {H:.1f} m, wind {u:.3f} m/s at stack height, class {cls}; sigma Briggs open country (b); "
            "stack, wind and end of rise (c)", "m")
    x = 500.0
    cq, u, H = ch.chi_q_at("D", x, "vented")
    put("ar41.concentration.D.500m", Qa * cq * math.exp(-lam * x / u), "Bq/m3",
        "ground centreline, class D, 500 m, about 10 min average; Q from key ar41.release_rate.stack, chi/Q as above", "m")
    for cat in ("RC1", "RC2"):
        for path in ("vented", "isolated"):
            Q = ch.released_activity(cat, path)
            d = ch.dose_per_nuclide(Q, "D", 300.0, path)
            note = ("300 m, class D, centreline, time-integrated over the passage; thyroid dose uses a one-organ model with "
                    "(c) biokinetics; cloud dose = photon kernel with buildup integrated over the whole plume, one energy per nuclide; "
                    "release inputs all (c); sigma from the Briggs open-country formulas (b); "
                    "NOT a design value")
            put(f"dose.{cat}.{path}.cloud_kerma.300m", d["cg_fin"].sum(), "Gy", note, "m")
            put(f"dose.{cat}.{path}.effective_inhalation.300m", ch.effective_inhalation(d), "Sv",
                note + "; iodine vapour only, adult, published coefficients (b, GSR Part 3)", "m")
            put(f"dose.{cat}.{path}.thyroid_inhalation.300m", d["thy"].sum(), "Gy", note, "m")
    return out


def main():
    h = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("Chapter 39 hand-over: tags b m; source and date in the JSON")
    for k, v in h.items():
        r.line(f"{k[:60]}")
        r.line(f"   {v['value']:.5g} {v['unit']} ({v['tag']})")
    c.save(r, "handover")
    fa = {"inventory.total_activity.shutdown": "فعالیت همه قلب در خاموشی"}
    for g, t in (("noble", "گاز نجیب"), ("halogen", "هالوژن"), ("alkali", "فلز قلیایی"),
                 ("tellurium", "تلوریم"), ("other", "بقیه")):
        fa[f"inventory.group.{g}.after_hold"] = f"گروه {t}، یک ساعت پس از خاموشی"
    for n, t in (("Xe-133", "زنون ۱۳۳"), ("I-131", "ید ۱۳۱"), ("I-133", "ید ۱۳۳"),
                 ("Cs-137", "سزیم ۱۳۷"), ("Kr-88", "کریپتون ۸۸")):
        fa[f"inventory.{n}.shutdown"] = f"{t} قلب در خاموشی"
    for cat in ("RC1", "RC2"):
        for p, t in (("vented", "دودکش"), ("isolated", "نشت")):
            b = f"[{cat}]{{.ltr}}، {t}"
            fa[f"release.{cat}.{p}.noble_total"] = "رهایش گاز نجیب، " + b
            fa[f"release.{cat}.{p}.I-131"] = "رهایش ید ۱۳۱، " + b
            fa[f"dose.{cat}.{p}.cloud_kerma.300m"] = "کرمای تابش ابر، " + b
            fa[f"dose.{cat}.{p}.effective_inhalation.300m"] = "دز مؤثر تنفس ید، " + b
            fa[f"dose.{cat}.{p}.thyroid_inhalation.300m"] = "دز تیروئید، " + b
    fa["ar41.release_rate.stack"] = "آهنگ رهایش آرگون ۴۱"
    fa["ar41.concentration.D.500m"] = "غلظت آرگون ۴۱، رده [D]{.ltr}، $500$ متر"
    for k in "CDE":
        fa[f"chi_q.stack.{k}.500m"] = f"$\\chi/Q$ دودکش، رده [{k}]{{.ltr}}، $500$ متر"
    assert set(fa) == set(h)
    unit = {"Bq": r"$\mathrm{Bq}$", "Bq/s": r"$\mathrm{Bq/s}$", "Bq/m3": r"$\mathrm{Bq/m^3}$",
            "s/m3": r"$\mathrm{s/m^3}$", "Gy": r"$\mathrm{Gy}$", "Sv": r"$\mathrm{Sv}$"}

    def num(x):
        if 0.01 <= abs(x) < 1e4:
            return f"${x:.4g}$"
        a, b = f"{x:.3e}".split("e")
        return "$" + a + r"\times10^{" + str(int(b)) + "}$"
    zw = chr(0x200b)
    rows = ["| چه عددی | مقدار | یکا | نام کلید |", "|:------|--:|:--|:-------|"]
    for k, v in h.items():
        kk = k.replace(".", "." + zw).replace("_", "_" + zw)
        rows.append(f"| {fa[k]} | {num(v['value'])} | {unit[v['unit']]} | [{kk}]{{.ltr}} |")
    cap = ("جدول تحویل فصل: عددهایی که فصل‌های دیگر می‌خوانند؛ همه (م). کرما و دزهای بزرگسال در $300$ متر و رده [D]{.ltr} است. "
           "شرط هر عدد در یادداشت همان کلید آمده است {#tbl-ch39-handover}")
    txt = ("<!-- GENERATED by companion/ch39/handover.py; do not edit. -->" + NL + NL + NL.join(rows)
           + NL + NL + ": " + cap + NL)
    with open(os.path.join(ROOT, "chapters", "39", "_39-gen-handover.qmd"), "w",
              encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


if __name__ == "__main__":
    os.makedirs(os.path.join(ROOT, "chapters", "39"), exist_ok=True)
    main()
