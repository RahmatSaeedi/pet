"""WE 3-12 (G): the campus nuclear-data decision record. Which evaluation
is used for which quantity, what the alternative is, how large the
difference is where both are in the data files, and what re-opens the
decision. The numbers are read from the data files.

Outputs: expected/we12_datarecord.txt, chapters/03/_03-gen-datarecord.qmd
"""
from __future__ import annotations

import common
from common import data, model, Report, write_qmd, R

TABLES = ["O-18(p,n)F-18", "Ni-64(p,n)Cu-64", "Ni-64(p,2n)Cu-63", "Ni-64(p,a)Co-61",
          "Ni-60(p,n)Cu-60", "Ni-61(p,n)Cu-61", "Ni-62(p,n)Cu-62", "Ni-62(p,2n)Cu-61",
          "Y-89(p,n)Zr-89", "Y-89(p,2n)Zr-88", "Zn-68(p,n)Ga-68", "Zn-68(p,2n)Ga-67",
          "Zn-66(p,n)Ga-66", "Zn-67(p,n)Ga-67", "Zn-67(p,2n)Ga-66"]

# [start: solve]
def alt_differences() -> list[tuple[str, float, float, float]]:
    """Half-lives where NUBASE2020 differs from ENSDF: (nuclide, ENSDF,
    NUBASE, difference in units of the combined 1-sigma)."""
    out = []
    for name, n in data.nuclear()["nuclides"].items():
        alt = n.get("alt_nubase2020")
        if not alt:
            continue
        h = n["half_life"]
        a = model.data.convert_time(alt["value"], alt["unit"], h["unit"])
        ua = model.data.convert_time(alt["unc"], alt["unit"], h["unit"])
        sig = (h["unc"] ** 2 + ua ** 2) ** 0.5
        out.append((name, h["value"], a, (a - h["value"]) / sig))
    return out


def tendl_q_offsets() -> list[tuple[str, float]]:
    """TENDL-2019 header Q minus AME2020 Q (keV) for this chapter's tables.

    The list is explicit: the data files are shared, and later chapters add
    tables (Ch 29's (p,pn) table broke a loop over all of them)."""
    out = []
    for key in TABLES:
        t = data.nuclear()["cross_sections"][key]
        tgt, rest = key.split("(")
        ch, prod = rest.split(")")
        proj, ej = ch.split(",")
        ejs = {"n": ["n"], "2n": ["n", "n"], "a": ["a"]}[ej]
        rx = R(tgt, proj, ejs, prod)
        out.append((key, (t["tendl_q_MeV"] - rx.q()) * 1000))
    return out
# [end: solve]


def main() -> None:
    nd = data.nuclear()
    r = Report()
    r.kv("nuclear-data release", nd["meta"]["release"])
    r.kv("retrieved", nd["meta"]["retrieved"])
    r.kv("TENDL-2019 tables of this chapter", len(TABLES), "d")
    r.line()
    r.line("Half-lives where NUBASE2020 differs from ENSDF")
    r.table(["nuclide", "ENSDF", "NUBASE2020", "diff/sigma"],
            [list(x) for x in alt_differences()],
            ["s", ".5g", ".5g", "+.1f"])
    r.line()
    r.line("TENDL-2019 header Q minus AME2020 Q (keV)")
    offs = tendl_q_offsets()
    r.table(["table", "offset keV"], [list(x) for x in offs], ["s", "+.1f"])
    big = [k for k, v in offs if abs(v) > 10]
    r.kv("tables with |offset| > 10 keV", ", ".join(big) or "none")
    r.save("companion/ch03/expected/we12_datarecord.txt")

    rows = [
        ("جرم اتمی و مقدار $Q$", "[AME2020]{.ltr}",
         "[AME2016]{.ltr}، جدول جرم درون یک کتابخانه مدل",
         "سازگار با ثابت‌های [CODATA 2018]{.ltr}",
         "انتشار ارزیابی جرم تازه"),
        ("نیمه‌عمر و نسبت انشعاب", "[ENSDF]{.ltr} از راه [NuDat 3]{.ltr}",
         "[NUBASE2020]{.ltr}",
         "یک ارزیابی برای همه داده‌های واپاشی",
         "ارزیابی تازه [ENSDF]{.ltr} یا اختلاف بیش از دو انحراف معیار"),
        ("فراوانی طبیعی", "[CIAAW 2024]{.ltr}", "[NIST]{.ltr}",
         "توصیه رسمی [IUPAC]{.ltr}", "جدول تازه [CIAAW]{.ltr}"),
        (r"سطح مقطع $^{18}\mathrm{O}(p,n)$",
         "جدول توصیه‌شده [IAEA]{.ltr}، چاپ ۲۰۰۱", "[TENDL-2019]{.ltr}",
         "بر اندازه‌گیری تکیه دارد و بازده هدف واقعی را درست می‌دهد",
         "ویرایش تازه همان جدول"),
        ("سطح مقطع پروتون روی بقیه هدف‌ها", "[TENDL-2019]{.ltr} (فقط شکل و نسبت)",
         "داده توصیه‌شده [IAEA]{.ltr}",
         "جدول عددی داده توصیه‌شده در دسترس نبود",
         "دسترسی به پورتال پزشکی [IAEA]{.ltr}؛ فصل @sec-ch29"),
        ("برد پوزیترون", "[Conti 2016]{.ltr} (مقاله مروری)", "شبیه‌سازی مونت‌کارلو",
         "تنها منبع وارسی‌شده", "داده ارزیابی‌شده یا اندازه‌گیری تازه"),
    ]
    lines = ["| کمیت | منبع به‌کاررفته | جایگزین | دلیل انتخاب | چه وقت بازنگری شود؟ |",
             "|----|----|----|------|------|"]
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    cap = (": سند تصمیم داده‌های هسته‌ای پردیس همایون (نسخه فصل ۳). "
           "{#tbl-ch03-datarecord}")
    write_qmd("datarecord", "\n".join(lines) + "\n\n" + cap)


if __name__ == "__main__":
    main()
