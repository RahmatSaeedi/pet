"""Generated tables of Chapter 36 (D-013). Never edit them by hand.

  _36-gen-ladder.qmd   the three-rung ladder (inventory, decay power)
  _36-gen-class.qmd    classification of the ten generic components
  _36-gen-valid.qmd    second-route table
"""
from __future__ import annotations

import json
import os

import common as c
from common import m, ROOT
import l_d_graded as lg

NL = chr(10)

VALID = {
    "1oo2 with a common cause: this chapter against Chapter 5": (
        "دو مسیر با علت مشترک", "همان رابطه، دو بار برنامه‌نویسی‌شده در این فصل و فصل @sec-ch05",
        "نه؛ فقط برنامه وارسی می‌شود"),
    "2oo3 at beta 0.1: closed form against enumeration of 8 states": (
        "دو از سه با سهم مشترک $0.1$", "شمردن هشت حالت سه کانال، در برابر فرمول",
        "نه؛ مدل یکی است"),
    "standby unavailability at 8760 h: exact against lam T / 2": (
        "عدم دسترس‌پذیری با آزمون سالانه", "تقریب $\\lambda T/2$ در برابر میانگین دقیق",
        "نه؛ جمله اول همان سری است"),
    "three rods left after one rod fails: this chapter against Chapter 15": (
        "ارزش سه میله", "عدد فصل @sec-ch15 در برابر عدد این فصل",
        "نه؛ هر دو یک مدل میله را به کار می‌برند"),
    "share lost with one rod missing: rod model against Chapter 15's Monte Carlo": (
        "کاهش نسبی ارزش میله‌ها با نبودن یک میله", "مونت‌کارلوی قلب در برابر مدل میله",
        "روش بله؛ هندسه و داده هسته‌ای نه"),
    "published 5 MW pool, constant spent-fuel heat, 50 to 100 C": (
        "استخر سوخت رآکتور پنج مگاواتی، گرمای ثابت", "ترازنامه ما با ورودی‌های مقاله، در برابر نتیجه منتشرشده آن",
        "نه؛ همان رابطه و همان ورودی‌ها. اختلاف از چگالی آب است"),
    "time to 100 C, equilibrium core: ANS-5.1-1979 groups against the summation": (
        "زمان رسیدن استخر به $100$ درجه، قلب تعادلی", "جمع نوکلئیدها، در برابر گروه‌های استاندارد [ANS-5.1-1979]{.ltr}",
        "داده واپاشی پاره‌های شکافت بله؛ تاریخچه و آب نه"),
    "time to 100 C, equilibrium core and rack: ANS-5.1-1979 groups against the summation": (
        "همان، با قفسه پر", "همان دو راه",
        "داده واپاشی قلب بله؛ تاریخچه، قفسه و آب نه"),
    "self-limited energy to the peak, 1.50 dollar ramp: ANL against this model": (
        "انرژی تا قله، همان گذرا", "همان دو راه",
        "برنامه بله؛ ضریب‌های پسخوراند از همان مرجع است"),
    "published 5 MW pool, core heat, 50 to 100 C: equilibrium core": (
        "استخر همان رآکتور، گرمای قلب", "گرمای واپاشی قلب تعادلی ما، در برابر استاندارد [ANS-5.1]{.ltr} در مقاله",
        "بله؛ تاریخچه تابش هم فرق دارد"),
    "published 5 MW pool, core heat, 50 to 100 C: 30 years without a stop": (
        "همان، با سی سال کار بی‌وقفه", "گرمای واپاشی ما پس از تابش بسیار بلند، در برابر همان مقاله",
        "بله؛ $12$ درصد کمبود گرما فقط توضیح احتمالی دارد"),
    "bare element: Chapter 32 line sum against the mean photon energy": (
        "کرمای مجموعه سوخت بی‌حفاظ", "همه فوتون‌ها با انرژی میانگین، در برابر جمع خط‌ها",
        "نه؛ توان فوتونی یکی است"),
    "decay energy to 1e8 s: Chapter 22 energy() against a converged quadrature of its ratio": (
        "انرژی واپاشی تا $10^8$ ثانیه", "انتگرال ریزتر همان منحنی در برابر انتگرال فصل @sec-ch22",
        "نه؛ فقط انتگرال وارسی می‌شود"),
    "self-limited peak power, 1.50 dollar ramp: ANL against this model": (
        "قله توان بی‌خاموشی، گذرای ۱٫۵ دلاری", "مدل ما در برابر مقدار منتشرشده آزمایشگاه آرگون",
        "برنامه بله؛ ضریب‌های پسخوراند از همان مرجع است"),
    "protected-ramp peak power, 1.50 dollar ramp with scram: ANL against this model": (
        "قله توان با خاموشی، همان گذرا", "مدل فصل @sec-ch37 در برابر همان مرجع",
        "برنامه بله؛ ورودی‌ها از همان مرجع است"),
    "peak power against feedback scale: Nordheim-Fuchs exponent against the fitted exponent": (
        "نمای قله توان بر حسب پسخوراند", "شبیه‌سازی کامل در برابر جواب تحلیلی نوردهایم–فوکس",
        "نه؛ خاصیت همین مدل است"),
    "ONB power ratio with the ANL factors: ANL published against Chapter 21's model": (
        "حاشیه آغاز جوشش", "مدل فصل @sec-ch21 در برابر مقدار منتشرشده",
        "برنامه بله؛ ضریب‌های کانال داغ نه"),
    "natural-circulation rise: Chapter 22 table against P/(W cp)": (
        "افزایش دمای آب در گردش طبیعی", "ترازنامه دستی در برابر جدول فصل @sec-ch22",
        "نه؛ دبی و توان از همان جدول است"),
}
PART = {
    "rod_drive_and_rods": "میله‌های کنترل و محرک آن‌ها",
    "scram_logic_channel_A": "کانال الف منطق خاموشی",
    "primary_pump": "پمپ مدار اول",
    "pool_water_makeup": "آب جبرانی استخر",
    "confinement_isolation_damper": "دریچه قطع تهویه ساختمان",
    "pool_liner": "پوشش فولادی استخر",
    "crane_over_pool": "جرثقیل بالای استخر",
    "cooling_tower_fan": "فن برج خنک‌کن",
    "radiation_monitor_stack": "پایشگر پرتو دودکش",
    "office_lighting": "روشنایی دفتر",
}
CONS = {"high": "زیاد", "medium": "متوسط", "low": "کم", "none": "هیچ"}


def ltr_num(x):
    a, b = f"{x:.2e}".split("e")
    return "$" + a + r"\times10^{" + str(int(b)) + "}$"


def save(name, head, align, rows, caption, label):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    txt = ("<!-- GENERATED by companion/ch36/gen_tables.py; do not edit. -->"
           + NL + NL + NL.join(out) + NL + NL + ": " + caption
           + " {#" + label + "}" + NL)
    with open(os.path.join(ROOT, "chapters", "36", name), "w",
              encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


def percent(rel):
    p = 100 * rel
    if abs(p) < 1e-9:
        return "$0$"
    if abs(p) < 0.005:
        return "کمتر از $0.005$ درصد"
    return f"${p:+.1f}$ درصد" if abs(p) >= 0.05 else f"${p:+.2f}$ درصد"


def main():
    lad = lg.ladder()
    names = {"low": "رآکتور پژوهشی کوچک", "HRR": "همایون", "ref": "رآکتور قدرت"}
    pw = {"low": r"$0.1$", "HRR": "$10$", "ref": "$3000$"}
    rows = [[names[k], pw[k], ltr_num(v["F"]), ltr_num(v["A_I"]),
             {"low": "$6.11$", "HRR": "$611$", "ref": r"$183\,000$"}[k]]
            for k, v in lad.items()]
    assert abs(lad["HRR"]["decay_kW"] - 611) < 0.5
    save("_36-gen-ladder.qmd",
         ["رآکتور", r"توان ($\mathrm{MW}$)", r"شکافت در ثانیه",
          r"ید ۱۳۱ ($\mathrm{Bq}$)", r"گرمای واپاشی در لحظه خاموشی ($\mathrm{kW}$)"],
         [":--"] + ["--:"] * 4, rows,
         "سه رآکتور با یک سوخت و یک طول چرخه. هر سه ستون آخر با توان متناسب‌اند",
         "tbl-ch36-ladder")
    cls = {1: "۱", 2: "۲", 3: "۳", 0: "بی‌رده"}
    rows = []
    for nm, fn, cons, red in c.a36("ssc_list"):
        rows.append([PART[nm], "دارد" if fn else "ندارد", CONS[cons],
                     "دارد" if red else "ندارد",
                     cls[m.classify(fn, cons, red)]])
    save("_36-gen-class.qmd",
         ["جزء", "کارکرد ایمنی", "پیامد خرابی", "جانشین مستقل", "رده"],
         [":----", ":--", ":--", ":--", ":--"], rows,
         "رده‌بندی آموزشی ده جزء عمومی با @eq-ch36-class. ویژگی‌ها داوری کتاب‌اند، نه مشخصات یک تأسیسات",
         "tbl-ch36-class")
    chk = json.load(open(os.path.join(ROOT, "companion", "ch36", "expected",
                                      "checks.json"), encoding="utf-8"))
    assert {r["name"] for r in chk} == set(VALID), \
        {r["name"] for r in chk} ^ set(VALID)
    rows = []
    for r in chk:
        q, how, ind = VALID[r["name"]]
        rows.append([q, how, percent(r["rel"]), ind])
    save("_36-gen-valid.qmd",
         ["کمیت", "راه دوم چه فرقی دارد؟", "اختلاف", "مستقل؟"],
         [":---", ":----", ":--", ":---"], rows,
         "وارسی‌های فصل. ستون دوم دو راه را به ترتیب نام می‌برد؛ اختلاف مثبت یعنی "
         "عدد راه نخست بزرگ‌تر است", "tbl-ch36-valid")
    print("gen_tables: 3 fragments written")


if __name__ == "__main__":
    main()
