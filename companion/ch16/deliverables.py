"""Chapter 16 hand-over table for later chapters (D-013): every value is read
from the chapter's own expected outputs, so a re-run propagates.

    python companion/ch16/deliverables.py
writes chapters/16/_16-gen-handover.qmd
"""
from __future__ import annotations

import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
EXP = os.path.join(HERE, "expected")


def value(name: str, key: str, field: int = 0) -> str:
    """The field-th token after the dotted leader of the line starting with key
    (or the field-th token after key on a table line)."""
    with open(os.path.join(EXP, name + ".txt"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                rest = line[len(key):]
                if ".." in rest:
                    rest = rest.split(" ", 1)[1].lstrip(". ")
                toks = rest.replace(",", " ").split()
                return toks[field]
    raise KeyError(f"{key!r} not in {name}")


def m(x: str) -> str:
    if "e" in x and x.replace(".", "").replace("e", "").replace("+", "").replace("-", "").isdigit():
        a, b = x.split("e")
        return f"${a}\\times10^{{{int(b)}}}$"
    return f"${x}$"


def pm(x: str, u: str) -> str:
    """value and error in ONE formula: two formulas side by side print in
    right-to-left order on a Persian page."""
    return f"${x}\\pm{u}$"


def rnd(x: str, n: int) -> str:
    """x rounded to n decimals, sign kept as printed."""
    sign = "+" if x.startswith("+") else ""
    return f"{sign}{float(x):.{n}f}"


def rows():
    r = []
    pcm = " [pcm]{.ltr}"
    r.append(("$k_\\infty$ سلول کم‌غنای تازه با کتابخانه سه‌گروهی: روش مشخصه‌ها؛ محک [ANL]{.ltr} و [EIR]{.ltr}",
              m(value("l_moc", "k-infinity")) + "؛ " + m(value("l_moc", "ANL EPRI-CELL k-infinity"))
              + " و " + m(value("l_moc", "EIR WIMS-D1 k-infinity")),
              "@sec-ch16-e-moc", "فصل @sec-ch17، مقدار مطلق فقط از محک"))
    r.append(("اثر $+1$ درصد جذب حرارتی آب بر $k_\\infty$ سلول، نسبی: برنامه؛ با دست",
              m(value("l_sensitivity", "MOC dk/k")) + "؛ "
              + m(value("l_sensitivity", "hand dk/k = -share x 0.01")) + " ($10^{-5}$)",
              "@sec-ch16-c-libraries", "فصل @sec-ch17"))
    r.append(("نسبت شار حرارتی در تله شار به سوخت در ردیف یک‌بعدی: پخش؛ مونت‌کارلو با همان داده",
              m(rnd(value("we5_trap", "diffusion trap/fuel (same data)"), 3)) + "؛ "
              + pm(rnd(value("we5_trap", "trap / fuel"), 3),
                   rnd(value("we5_trap", "trap / fuel", 1), 3)),
              "@exm-ch16-we5", "فصل @sec-ch26، فقط اختلاف نسبی دو روش"))
    r.append(("$k$ همان ردیف: پخش؛ مونت‌کارلو؛ اختلاف نسبی",
              m(value("we6_codes", "row diffusion vs MC", 2)) + "؛ "
              + pm(value("we5_trap", "k (collision estimator)"),
                   value("we5_trap", "k (collision estimator)", 2)) + "؛ "
              + m(value("we6_codes", "row diffusion vs MC", 4)) + " ($10^{-5}$)",
              "@sec-ch16-j-codes", "فصل @sec-ch17"))
    r.append(("ضریب ناپیوستگی گره سوخت با شکاف پر از آب، گروه ۱ و ۲",
              m(value("l_adf", "lattice ADF G1, G2 (reflective node)")) + " و "
              + m(value("l_adf", "lattice ADF G1, G2 (reflective node)", 1)),
              "@sec-ch16-f-adf", "فصل @sec-ch17"))
    r.append(("شیب لگاریتمی گیراندازی گروه ۳ تا ۱۰ الکترون‌ولت با دمای سوخت، در ۶۰۰ کلوین",
              m(value("we7_doppler", "d ln sigma_eff / dT at 600 K")) + " بر کلوین",
              "@exm-ch16-doppler", "فصل @sec-ch17"))
    r.append(("خطای نسبی موجودی اورانیم ۲۳۵ پس از یک گام زمانی ۱۰۰ روزه: شار آغاز گام؛ پیش‌بین–اصلاح‌گر",
              m(value("we8_depletion", "1 ", 1)) + "؛ " + m(value("we8_depletion", "1 ", 3)),
              "@exm-ch16-depletion", "فصل @sec-ch14، تأیید روش"))
    r.append(("سوگیری نسبی $k$ در شانزده آزمایش **انتخابی** کم‌غنا با [ENDF/B-VIII.1]{.ltr}، بازه ۹۵ درصد میانگین",
              pm(value("we3_ce", "VIII.1", 4), str(round(float(value("we3_ce", "VIII.1", 3)) * 1e5)))
              + " ($10^{-5}$)",
              "@exm-ch16-we3", "فصل @sec-ch17"))
    r.append(("سوگیری نسبی و انحراف معیار همه $252$ آزمایش حرارتی کم‌غنای همان جدول، با همان کتابخانه",
              m(value("l_series", "all ", 2)) + "؛ " + m(value("l_series", "all ", 3)) + " ($10^{-5}$)",
              "@sec-ch16-j-validation", "فصل @sec-ch17 و @sec-ch18"))
    r.append(("افزایش $\\Sigma_a$ حرارتی سلول، وقتی هیدروژن آزاد جای هیدروژن مقید بنشیند: مغز سوخت؛ آب",
              m(value("l_bound", "Sigma_a thermal, meat, 1/cm", 2)) + "؛ "
              + m(value("l_bound", "Sigma_a thermal, water, 1/cm", 2)) + " درصد",
              "@sec-ch16-d-bound", "فصل @sec-ch17"))
    r.append(("انحراف معیار هفت محاسبه محک، سوخت کم‌غنا: $\\rho$ آغاز چرخه؛ افت واکنش‌پذیری در طول چرخه",
              m(value("we6_codes", "LEU: sd of BOL rho vs sd of loss, pcm")) + "؛ "
              + m(value("we6_codes", "LEU: sd of BOL rho vs sd of loss, pcm", 2)) + pcm,
              "@exm-ch16-we6", "فصل @sec-ch17"))
    r.append(("تعداد تاریخچه فعال برای یک درصد خطای نسبی در شار حرارتی در تله شار، ردیف یک‌بعدی، با فرض نسل‌های مستقل",
              m(value("we5_trap", "histories for R = 1 % (analog)")),
              "@exm-ch16-we5", "فصل @sec-ch26"))
    r.append(("نسبت غلبه: نیم‌ردیف متقارن؛ ردیف کامل",
              m(value("we10_entropy", "dominance ratio k2/k1 (diffusion)")) + "؛ "
              + m(value("we10_entropy", "dominance k2/k1, full row")),
              "@sec-ch16-i-keff", "فصل @sec-ch17"))
    r.append(("تعداد نسل برای کم کردن خطای چشمه به یک‌صدم: نیم‌ردیف؛ ردیف کامل",
              m(value("we10_entropy", "generations to cut an error 100x")) + "؛ "
              + m(value("we10_entropy", "generations to cut a tilt 100x")),
              "@exm-ch16-entropy", "فصل @sec-ch17"))
    return r


def main():
    out = ["<!-- GENERATED by companion/ch16/deliverables.py; do not edit. -->\n\n",
           "| کمیت | مقدار | از کجا؟ | به کار کدام فصل‌ها می‌آید |\n",
           "|:----------------------|:----------------|:----------|:---------|\n"]
    for a, b, c, d in rows():
        out.append(f"| {a} | {b} | {c} | {d} |\n")
    out.append("\n: عددهای تحویلی فصل ۱۶. نتیجه آموزشی است، نه مقدار طراحی {#tbl-ch16-handover}\n")
    p = os.path.join(ROOT, "chapters", "16", "_16-gen-handover.qmd")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(out))
    print("wrote", os.path.relpath(p, ROOT), len(out) - 4, "rows")


if __name__ == "__main__":
    main()
