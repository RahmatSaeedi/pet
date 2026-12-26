"""DS-VIII tasks 1 and 2: the class, the ground, the box on the roof; inputs table."""
from __future__ import annotations

import ds8_lib as L
from ds8_lib import M

SRC = "companion/ch47/ds8_levels.py"


def box_rows() -> dict:
    """Both boxes at every class: acceleration (g), tension, shear (kN)."""
    r, out = L.roof(), {}
    for n, c in L.classes().items():
        out[n] = {k: dict(a=r[k] * c["a"], **L.box(r[k] * c["a"])) for k in ("stiff", "soft", "mean30", "mean4")}
    return out


def inputs() -> str:
    h, r, w = L.hazard_points(), L.roof(), L.wall_inputs()
    m46 = L.load(46, "model")
    F = m46.impulsive_wall_force(w["L"], w["h"], 0.3 * L.G46) / 1e3
    arm = m46.impulsive_wall_moment(w["L"], w["h"], 1.0) / m46.impulsive_wall_force(w["L"], w["h"], 1.0)
    f, t, s = L.footing(), L.tank(), L.slosh(1.0)
    fw = L.fire_net()
    c = L.classes()
    mm = lambda x, u, d="": rf"${x:{d}}\ \mathrm{{{u}}}$"  # noqa: E731
    skid, st = L.R("st.skid"), L.val(45, "modal.bldg3.base_shear_cqc")
    flo = L.R("st.ground_motion")["f_lo_Hz"]
    leak = L.val(46, "leakage.reference_wall.litres_per_day_per_metre_of_crack")
    rows = [["۱", f"شتاب بیشینه زمین، دوره بازگشت {M(n)} سال", rf"${a:.3f}\,g$", "@sec-ch42-d-curve"]
            for n, (_, a) in zip((475, 2475, 10000), h)]
    rows += [["۱", f"بسامد فراگذشت [{n}]{{.ltr}}، در سال", rf"${round(x['rate'] / 10 ** e)}\times10^{{{e}}}$", "@tbl-ch45-classes"]
             for (n, x), e in zip(c.items(), (-3, -3, -4, -4))]
    rows += [
        ["۱", "عمر آموزشی", r"$60$ سال", "@sec-ch42-c-poisson"],
        ["۲", "شتاب بام تقسیم بر شتاب زمین، رکورد فصل ۴۵", M(r["up"], ".2f"), "@sec-ch45-i-isrs"],
        ["۲", r"ضریب جعبه $4\ \mathrm{Hz}$ روی بام؛ برای جعبه سفت یک است", M(r["k4"], ".2f"), "@tbl-ch45-boxes"],
        ["۲", "وزن جعبه", mm(L.box(0)["W"], "kN", ".2f"), "@sec-ch45-i-anchor"],
        ["۲", "پهنای جعبه", mm(skid["width_m"], "m"), "@sec-ch45-i-anchor"],
        ["۲", "ارتفاع مرکز جرم جعبه", mm(skid["h_cg_m"], "m"), "@sec-ch45-i-anchor"],
        ["۲", "بازوی مهار دور", mm((skid["width_m"] + skid["anchor_x_m"]) / 2, "m"), "@sec-ch45-i-anchor"],
        ["۳", "ارتفاع آب؛ ارتفاع دیوار را هم همین می‌گیریم", mm(w["h"], "m", ".0f"), "@sec-ch46-c2-hydro"],
        ["۳", "ضخامت دیوار", mm(w["t"], "m"), "@sec-ch46-c2-hydro"],
        ["۳", "چگالی بتن", mm(w["rho"], "kg/m^3", ".0f"), "@sec-ch46-c2-hydro"],
        ["۳", "استحکام کششی فرضی بتن", mm(w["fct"], "MPa"), "@sec-ch46-c-strain"],
        ["۳", "تنش آب ساکن در پای دیوار کنسول", mm(w["water"], "MPa", ".3f"), "@tbl-ch46-twowalls"],
        ["۳", "بزرگی تنش گرما در دیواری که خم نمی‌شود", mm(w["heat"], "MPa", ".3f"), "@tbl-ch46-twowalls"],
        ["۳", r"نیروی آب شتاب‌دار روی هر متر دیوار، با $0.3\,g$", mm(F, "kN", ".1f"), "@sec-ch46-d-impulsive"],
        ["۳", "ارتفاع اثر این نیرو از کف", mm(arm, "m", ".2f"), "رابطه زیر جدول"],
        ["۳", "دوره تناوب موج اول", mm(s["T"], "s", ".2f"), "@sec-ch46-d2-convective"],
        ["۳", r"بالا آمدن سطح آب برای هر $1\,g$ شتاب طیفی", mm(s["rise"], "m", ".2f"), "@eq-ch46-eta"],
        ["۳", "شتاب طیفی رکورد در دوره تناوب موج، تقسیم بر شتاب زمین", M(s["ratio"], ".3f"), "برنامه این کارگاه"],
        ["۳", "کمترین بسامد نوسان‌های سازنده رکورد", mm(flo, "Hz"), "برنامه فصل @sec-ch45"],
        ["۴", r"وزن ساختمان سه‌طبقه، $550$ تن ضربدر $9.81$", mm(f["W"], "kN", ".0f"), "@sec-ch45-i-tuned"],
        ["۴", "برش پایه کشسان ساختمان، تراز $2475$ ساله", mm(st, "kN", ".0f"), "@sec-ch45-u-handover"],
        ["۴", "ضریب نیروی افقی پی، کسری از شتاب $475$ ساله", M(1 / f["half"]), "@exm-ch47-we1"],
        ["۴", "ارتفاع نیروی افقی از کف پی", mm(f["h"], "m", ".0f"), "@exm-ch47-we1"],
        ["۴", "پهنای پی نواری پردیس", mm(f["B"], "m", ".0f"), "@sec-ch47-e-terz"],
        ["۴", "وزن مخزن خالی و خاک روی آن", mm(t["W"], "kN", ".0f"), "@sec-ch47-g-uplift"],
        ["۴", "مساحت کف مخزن", mm(t["A"], "m^2", ".2f"), "@sec-ch47-g-uplift"],
        ["۴", "عمق کف مخزن از سطح زمین", mm(t["zb"], "m"), "@sec-ch47-g-uplift"],
        ["۴", "عمق سطح آب از سطح زمین، عادی", mm(2, "m"), "@sec-ch47-g-uplift"],
        ["۴", "همان، در تراز سیل صدساله رودخانه", mm(t["zflood"], "m", ".2f"), "@sec-ch47-g-uplift"],
        ["۴", "شتاب قائم تقسیم بر شتاب افقی", M(L.KV), "فرض این کارگاه"],
        ["۴", "آب آتش‌نشانی، باران و مایع ریخته‌شده، بدون حاشیه", mm(fw, "m^3", ".0f"), "@sec-ch47-j-fire"],
        ["۴", "حاشیه حجم حوض", "$20$ درصد", "@sec-ch47-j-fire"],
        ["۴", r"آب استخر، $10\times4\times7$ متر", r"$280\ \mathrm{m^3}$", "@sec-ch46-d3-response"],
        ["۴", r"نشت هر متر ترک سراسری به عرض $0.14$ میلی‌متر، در پای دیوار", rf"${leak:.1f}$ لیتر در روز", "@tbl-ch46-handover"],
    ]
    assert abs(c["SC-D"]["a"] - h[2][1]) < 1e-9
    return L.table(["کار", "کمیت", "مقدار", "از کجا آمده است؟"], rows,
                   "داده‌های کارگاه. همه با ورودی آموزشی ساخته شده‌اند و هیچ‌کدام مقدار طراحی نیست.",
                   "tbl-ch47-ds8-inputs", SRC, [":---:", ":-------", ":------", ":----"], [6, 50, 20, 24])


def main():
    rep = L.Report()
    rep.line("DS-VIII tasks 1 and 2: one ground motion, four invented classes")
    rep.line("class   per year   PGA g   P(once in 60 a)")
    cl = L.classes()
    for n, c in cl.items():
        rep.line(f"{n}   {c['rate']:.1e}   {c['a']:.4f}   {c['life']:.4f}")
    rep.kv("PGA of SC-D over SC-A", cl["SC-D"]["a"] / cl["SC-A"]["a"], ".3f")
    r = L.roof()
    rep.line()
    rep.kv("roof over ground, record of Ch 45", r["up"], ".3f")
    rep.kv("roof over ground, mean of 400 records", r["mean30"], ".3f")
    rep.kv("4 Hz box over ground, same record", r["soft"], ".3f")
    rep.kv("4 Hz box over ground, mean of 400", r["mean4"], ".3f")
    rep.kv("tension starts at box acceleration", L.box(1.0)["onset"], ".2f", "g")
    g0, g1 = L.box_onset() / r["up"], L.box_onset(L.KV) / r["up"]
    rep.kv("same, on the ground; return period", f"{g0:.3f} g; {1 / L.rate(g0):.0f}", "", "a")
    rep.kv("with the roof going down at half", f"{L.box_onset(L.KV):.3f}; on the ground {g1:.3f}", "", "g")
    a = r["up"] * cl["SC-A"]["a"]
    rep.kv("SC-A tension then", L.box(a, L.KV * a)["T"], ".2f", "kN")
    rep.line()
    rep.line("class  stiff: a g    T kN    V kN   4 Hz: a g    T kN    V kN   T(mean)")
    for n, b in box_rows().items():
        s, q = b["stiff"], b["soft"]
        rep.line(f"{n}  {s['a']:9.3f} {s['T']:8.2f} {s['V']:7.2f}  {q['a']:9.3f} {q['T']:7.2f} {q['V']:7.2f} {b['mean30']['T']:8.2f}")
    rep.line()
    rep.line("building frequency scaled: 4 Hz box over ground")
    for x, k in L.box_frequency_shift():
        rep.line(f"  x {x:.2f}   {k:7.2f}")
    L.save("ds8_levels", rep)
    L.write_fragment("_47-gen-ds8-inputs.qmd", inputs())


if __name__ == "__main__":
    main()
