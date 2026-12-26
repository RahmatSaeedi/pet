"""Chapter 2 lesson (sec-ch02-i-tests): published NEMA NU 2-2018 (or -2012)
results of six scanners next to the teaching scanner HS-1.

Writes companion/ch02/expected/scanners.txt and chapters/02/_02-gen-scanners.qmd.
"""
from __future__ import annotations

import inputs
import model
from inputs import data
from homayoun.report import Report
from common import write_fragment, ltr

ROWS = [("Discovery MI (5 rings)", "dmi5"), ("Biograph Vision", "vision"),
        ("Omni Legend", "omni"), ("Quadra, MRD 85", "quadra_mrd85"),
        ("Quadra, MRD 322", "quadra_mrd322"),
        ("uMI Panorama GS", "panorama"), ("uEXPLORER", "uexplorer")]
NO_CLOCK = ("Omni Legend",)          # BGO crystals, no time of flight


# [start: solve]
def solve():
    rows = [(name, inputs.published(key)) for name, key in ROWS]
    sc = inputs.scanner_hs1()
    a_pk = model.necr_peak(sc, 1.0)
    t, s, r, _, _ = model.count_rates(a_pk, sc)
    hs1 = {"afov_cm": data.reg("hs1.afov_cm"), "tof_ps": None,
           "s_cps_per_kBq": None,
           "necr_kcps": float(model.necr(t, s, r)) / 1e3,
           "necr_at": a_pk}
    return rows, hs1
# [end: solve]


def main():
    rows, hs1 = solve()
    allrows = rows + [("HS-1 (teaching, k = 1)", hs1)]
    r = Report()

    def c(v, spec):
        return "-" if v is None else format(v, spec)
    r.table(["scanner", "AFOV cm", "TOF ps", "s cps/kBq", "NECR kcps",
             "at kBq/mL"],
            [[n, c(d["afov_cm"], ".1f"),
              "none" if n in NO_CLOCK else c(d["tof_ps"], ".0f"),
              c(d["s_cps_per_kBq"], ".1f"), c(d["necr_kcps"], ".0f"),
              c(d["necr_at"], ".1f")] for n, d in allrows],
            ["s"] * 6)
    r.line("- = not read in a verified source (HS-1: not defined); none = the")
    r.line("scanner has no time of flight")
    r.save("companion/ch02/expected/scanners.txt")

    fa_digits = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")

    def cell(v, spec="g"):
        return "—" if v is None else format(v, spec).translate(fa_digits)
    lines = ["| اسکنر | طول حلقه (سانتی‌متر) | تفکیک‌پذیری زمانی (پیکوثانیه) "
             "| حساسیت (شمارش بر ثانیه بر کیلوبکرل) | قله [NECR]{.ltr} "
             "(هزار در ثانیه) | غلظت قله (کیلوبکرل در میلی‌لیتر) |",
             "|:------------|:--:|:----:|:-----:|:----:|:-----:|"]
    for n, d in allrows:
        name = "اسکنر آموزشی ما" if n.startswith("HS-1") else ltr(n)
        clock = "ندارد" if n in NO_CLOCK else cell(d["tof_ps"], ".0f")
        lines.append(f"| {name} | {cell(d['afov_cm'])} | {clock} | "
                     f"{cell(d['s_cps_per_kBq'], '.3g')} | "
                     f"{cell(d['necr_kcps'], '.0f')} | "
                     f"{cell(d['necr_at'], '.3g')} |")
    lines += ["", ": نتیجه‌های منتشرشده هفت پیکربندی اسکنر، و اسکنر آموزشی ما با "
              "$k_R=1$. خط تیره در سطر آخر یعنی برای اسکنر خیالی این عدد را "
              "تعریف نکرده‌ایم، و در سطرهای دیگر یعنی در منبعی که خواندیم نبود. "
              "منبع‌ها در پیوست @sec-app-d هستند. {#tbl-ch02-scanners}"]
    write_fragment("scanners", "scanners.py", lines)


if __name__ == "__main__":
    main()
