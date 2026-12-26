"""DS-I: CDR section 1 summary table - demand, volume bases, screening,
supply decision and its sensitivity, price of the decision on each volume
basis, availability target - assembled from the Chapter 1 and Chapter 5
programs.

Writes companion/ch05/expected/ds1.txt and chapters/05/_05-gen-cdr1.qmd.
Chapter 1 inputs used: we5_mc.simulate / summary (10-year demand),
we6_constraints.solve (year of the third scanner), we2_batches.solve
(campus FDG patients, two-batch EOB), model.epi_scans + inputs (need).
Days without FDG carry their shared causes (we2_reliability.compare); the
totals are those of we3_mcda, whose reliability score of B and C (9.7) is
the one without a shared cause (with it 9.6; double_count.py).
"""
from __future__ import annotations

import os

from common import data, load, fdg_need_per_year, all_need_per_year
from homayoun.report import Report, ROOT
import lcod_curve
import we2_reliability
import we3_mcda
import we11_mcda_mc


def fa(x) -> str:
    """A number as the book's tables print it: Persian digits, decimal comma
    of the book (U+066B) and no thousands mark."""
    return str(x).translate(str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫"))


def ch1_inputs():
    we5, we6 = load(1, "we5_mc"), load(1, "we6_constraints")
    _, n = we5.simulate(1)
    _, p50, p90, _, _ = we5.summary(n, 0, 0)
    d50, d90, _, table, _, _ = we6.solve()
    scan = next(t for t in table if t[0].startswith("scanners"))
    cap_p = data.reg("ch01_teaching.planned_utilization") * scan[1]  # A-000
    plan = tuple(next((k + 1 for k, v in enumerate(d) if v > cap_p), None)
                 for d in (d50, d90))
    n_fdg, *_, two = load(1, "we2_batches").solve()
    return (p50[-1], p90[-1], (scan[2], scan[3]), plan, n_fdg,
            sum(p[4] for p in two), (p50[0], p90[0]))


# [start: solve]
def solve():
    p50, p90, yrs, yrs_plan, n_fdg, eob2, year1 = ch1_inputs()
    fdg, need = fdg_need_per_year(), all_need_per_year()
    out = we3_mcda.solve()
    total, crit, p_bc, cross = out[2], out[3], out[5], out[9]
    lose = {c: we3_mcda.overturn(out[0], out[1], crit.index(c))[0][0]
            for c in ("product_breadth", "strategic", "reliability")}
    fa, fb, d_star, base, reach, net, rows = lcod_curve.solve()
    price = {k: (lcod_curve.annual_cost("B", d) - lcod_curve.annual_cost("A", d))
             / 1e6 for k, d in (("catch", base), ("reach", reach), ("all", net))}
    days = {k: v[1] for k, v in we2_reliability.compare().items()}
    return dict(need=need, fdg=fdg, p50=p50, p90=p90, yrs=yrs, yrs_plan=yrs_plan,
                n_fdg=n_fdg, eob2=eob2, totals=total, p_bc=p_bc[0],
                b_over_c=we11_mcda_mc.solve(1)[3],
                w_breadth=cross[crit.index("product_breadth")],
                w_strat=cross[crit.index("strategic")], price=price,
                ramp=lcod_curve.ramp_difference(), d_star=d_star, reach=reach,
                net90=p90 * fdg / need + (net - base),
                days_b=days["cyclotron and a supplier"],
                days_a=days["two like suppliers"],
                days_a_unlike=days["two unlike suppliers"],
                p50_1=year1[0], p90_1=year1[1], all_hosp=net,
                a_loses=lose, per_scan=price["catch"] * 1e6 / 500)
# [end: solve]


def main():
    d = solve()
    r = Report()
    for k, v in d.items():
        if isinstance(v, dict):
            for k2, v2 in v.items():
                r.kv(f"{k} {k2}", f"{v2:.4g}")
        elif isinstance(v, float):
            r.kv(k, f"{v:.6g}")
        else:
            r.kv(k, v if isinstance(v, (str, int)) else str(v)[:40])
    r.save("companion/ch05/expected/ds1.txt")
    t, pr = d["totals"], d["price"]
    rows = [
        ("نیاز سالانه منطقه؛ از آن، دوزهای [FDG]{.ltr}",
         f"{fa(round(d['need']))} اسکن؛ {fa(round(d['fdg'] + 1e-9))} دوز", "فصل ۱"),
        ("تقاضای سال اول: میانه؛ صدک ۹۰",
         f"{fa(round(d['p50_1']))}؛ {fa(round(d['p90_1']))} اسکن", "فصل ۱"),
        ("تقاضای سال دهم: میانه؛ صدک ۹۰",
         f"{fa(round(d['p50']))}؛ {fa(round(d['p90']))} اسکن", "فصل ۱"),
        ("سالی که تقاضا به ظرفیت دو اسکنر با بهره‌وری ۰٫۸۵ می‌رسد: میانه؛ صدک ۹۰",
         f"سال {fa(d['yrs_plan'][0])}؛ سال {fa(d['yrs_plan'][1])}", "فصل ۱"),
        ("[FDG]{.ltr} مرکز پردیس در یک روز",
         f"{fa(d['n_fdg'])} بیمار؛ {fa(format(d['eob2'], '.1f'))} گیگابکرل در دو سری", "فصل ۱"),
        ("دوز سالانه: منطقه با بیمارستان‌های الف و ب؛ با هر سه",
         f"{fa(round(d['reach'] + 1e-9))}؛ {fa(round(d['all_hosp'] + 1e-9))} دوز", "درس هزینه ترازشده"),
        ("حجم سربه‌سر سیکلوترون و خرید", f"{fa(round(d['d_star']))} دوز در سال", "درس هزینه ترازشده"),
        ("بیشترین سفارش: سال دهم، صدک ۹۰، هر سه بیمارستان",
         f"{fa(round(d['net90']))} دوز در سال", "محاسبه‌شده"),
        ("امتیاز کل خرید؛ سیکلوترون؛ سیکلوترون و رآکتور", "؛ ".join(fa(f"{x:.2f}") for x in t), "درس معنای وزن"),
        ("وزن تعویض رتبه خرید و گزینه رآکتوردار: تنوع محصول؛ ارزش راهبردی",
         f"{fa(format(d['a_loses']['product_breadth'], '.2f'))}؛ {fa(format(d['a_loses']['strategic'], '.2f'))}",
         "درس حساسیت به وزن‌ها"),
        ("هیئت‌هایی که سیکلوترون را از گزینه رآکتوردار جلوتر می‌گذارند: با وزن‌های نامطمئن؛ با وزن‌ها و نمره‌های نامطمئن",
         f"{fa(round(100 * d['p_bc']))}؛ {fa(round(100 * d['b_over_c']))} درصد هیئت‌ها", "درس روش مونت‌کارلو"),
        ("وزن تعویض رتبه سیکلوترون و گزینه رآکتوردار: تنوع محصول؛ ارزش راهبردی",
         f"{fa(format(d['w_breadth'], '.3f'))}؛ {fa(format(d['w_strat'], '.3f'))}", "درس حساسیت به وزن‌ها"),
        ("هزینه اضافی سالانه سیکلوترون نسبت به خرید: فقط منطقه؛ با بیمارستان‌های الف و ب؛ با هر سه",
         f"{fa(format(pr['catch'], '.2f'))}؛ {fa(format(pr['reach'], '.2f'))}؛ "
         f"{fa(format(pr['all'], '.2f'))} میلیون", "درس هزینه ترازشده"),
        ("میانگین همین هزینه اضافی در ده سال اول، اگر فقط منطقه باشد و تقاضا کم‌کم رشد کند",
         f"{fa(format(d['ramp'], '.2f'))} میلیون", "درس ارزش صبر کردن"),
        ("هزینه اضافی برای هر اسکن $^{11}\\mathrm{C}$، با ۵۰۰ اسکن در سال",
         f"{fa(round(d['per_scan']))} واحد", "مثال ۵-۵"),
        ("روز خالی [FDG]{.ltr} در سال: دو فروشنده هم‌نوع؛ دو فروشنده ناهم‌نوع؛ سیکلوترون و یک فروشنده",
         f"{fa(format(d['days_a'], '.2f'))}؛ {fa(format(d['days_a_unlike'], '.2f'))}؛ "
         f"{fa(format(d['days_b'], '.2f'))}", "درس خرابی با علت مشترک"),
    ]
    out = ["<!-- GENERATED by companion/ch05/ds1.py; do not edit. -->", "",
           "| کمیت | مقدار | از کجا |", "|:--------|:------|:---|"]
    out += [f"| {a} | {b} | {c} |" for a, b, c in rows]
    out += ["", ": عددهای پایه چهار برگه، از فصل‌های ۱ و ۵ (نتیجه آموزشی). {#tbl-ch05-cdr1}", ""]
    with open(os.path.join(ROOT, "chapters", "05", "_05-gen-cdr1.qmd"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out))


if __name__ == "__main__":
    main()
