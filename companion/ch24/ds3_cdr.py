"""DS-III deliverable: every number of chapter 3 of the teaching design
report (thermal hydraulics and materials) in one table, assembled from the
DS-III task programs, which read the owner chapters by name. No number in
the table is typed by hand.

Writes expected/ds3_cdr.txt and chapters/24/_24-gen-cdr3.qmd (tbl-ch24-cdr3).
"""
from __future__ import annotations

from ds3_lib import R, Report, pct_of, sci, write_fragment
import ds3_decay
import ds3_flow
import ds3_materials

B, M, C = "(ب)", "(م)", "(ج)"
SEP = "؛ "


def m(x: float, spec: str) -> str:
    return f"${x:{spec}}$"


def two(a: float, b: float, spec: str) -> str:
    return m(a, spec) + SEP + m(b, spec)


# [start: rows]
def rows() -> list:
    """(section, quantity, value, tag, how sure)."""
    fl, dc, ma = ds3_flow.solve(), ds3_decay.solve(), ds3_materials.solve()
    h19, h20, h21, v = fl["h19"], fl["h20"], fl["h21"], fl["v"]
    be, ou, rr = fl["two"]["bench"], fl["two"]["ours"], fl["rises"]
    pl = fl["plates"]["mean plate"]
    ob, oo, cap = ma["ox"]["bench"], ma["ox"]["ours"], dc["cap"]
    gap, bl, loc = ma["gap"], ma["be"], ma["local"]
    ww = ds3_decay.nc_wall(dc["src"]["1 h"][1] * 1e3)
    k = ds3_decay.coupled()
    p = lambda t: dc["src"][t][1]                          # noqa: E731
    ltr = lambda t: "[" + t + "]{.ltr}"                    # noqa: E731
    return [
        ("3.1", "توان (مگاوات)؛ دبی حلقه، " + ltr("m³/h") + "؛ آب ورودی، "
         + ltr("°C"),
         SEP.join(m(float(R(k)), "g") for k in (
             "hrr.power", "hrr.coolant_flow", "hrr.inlet_temperature")),
         B, "مشخصات منتشرشده"),
        ("3.1", "شار گرما، " + ltr("W/cm²") + ": صفحه میانگین؛ بیشینه قلب ما؛ "
         "بیشینه با ضریب‌های محک",
         SEP.join(m(x / 1e4, ".2f") for x in (
             h19["qpp_mean_W_m2"], ou["qmax"], be["qmax"])),
         M, "با همه توان به جای سهم صفحه‌ها، میانگین "
         + m(h19["qpp_mean_all_power_W_m2"] / 1e4, ".2f")),
        ("3.1", "سرعت آب کانال درونی، " + ltr("m/s") + "؛ $h$ میانگین، "
         + ltr("W/(m² K)"),
         m(v["inner"], ".3f") + SEP + m(h21["h_mean_ch20_W_m2K"], ".0f"),
         M, "با سهم برابر " + m(v["equal"], ".3f") + " و "
         + m(h21["h_mean_v551_W_m2K"], ".0f")),
        ("3.1", "کنارگذر (درصد دبی)؛ افت فشار قلب، " + ltr("kPa"),
         m(100 * h20["bypass_fraction"], ".2f") + SEP
         + m(h20["dp_core_Pa"] / 1e3, ".2f"),
         M, "تقسیم افت فشار در دو فصل یکی نیست"),
        ("3.1", "گرم شدن آب، " + ltr("K") + ": دبی حلقه؛ مجموعه‌ها؛ کانال درونی",
         SEP.join(m(rr[k], ".2f") for k in ("loop", "elements", "ch19")),
         M, "یک توان با سه دبی؛ گرم شدن قلب عدد دوم است"),
        ("3.2", "صفحه میانگین، " + ltr("°C") + ": بیشینه دمای دیواره؛ بیشینه دمای مغز "
         "سوخت",
         two(pl["T_wall_max_C"], pl["T_meat_max_C"], ".1f"), M,
         "بدون ضریب مهندسی و بدون اکسید"),
        ("3.2", "کانال داغ قلب ما، " + ltr("°C") + ": آب خروجی؛ بیشینه دمای دیواره",
         two(ou["T_out"], ou["Tw"], ".1f"), M,
         "با روش آمیخته، دمای دیواره " + m(ou["mixed_Tw"], ".1f")),
        ("3.2", "کانال داغ با ضریب‌های محک، همان دو دما",
         two(be["T_out"], be["Tw"], ".1f"), M,
         "با روش آمیخته، دمای دیواره " + m(be["mixed_Tw"], ".1f")),
        ("3.3", "نسبت توان آغاز جوشش هسته‌ای: قلب ما؛ ضریب‌های محک",
         two(ou["onb"], be["onb"], ".2f"), M, "با روش آمیخته "
         + m(ou["mixed_onb"], ".2f") + " و " + m(be["mixed_onb"], ".2f")),
        ("3.3", "نسبت توان آغاز ناپایداری جریان: قلب ما؛ ضریب‌های محک",
         two(ou["ofi"], be["ofi"], ".2f"), M,
         "به ثابت رابطه ویتل–فورگان بستگی دارد"),
        ("3.3", "نسبت شار گرمای بحرانی، قلب ما: میرشاک؛ سودو–کامیناگا",
         two(ou["mirshak"], ou["sk"], ".2f"), M,
         "دو رابطه، حدود دو برابر اختلاف؛ در پایین‌ترین کران داده‌ها، دومی "
         + m(ds3_flow.SK_LOW * ou["sk"], ".2f")),
        ("3.4", "گرمای واپاشی، همه، " + ltr("kW")
         + ": یک دقیقه؛ یک ساعت؛ یک روز",
         SEP.join(m(dc["total"][t], ".1f") for t in ("1 min", "1 h", "1 d")),
         M, "با $^{239}\\mathrm{U}$ و $^{239}\\mathrm{Np}$"),
        ("3.4", "سهم پاره‌های شکافت، بدون $^{239}\\mathrm{U}$ و "
         "$^{239}\\mathrm{Np}$، " + ltr("kW") + "، در همان سه لحظه",
         SEP.join(m(p(t), ".1f") for t in ("1 min", "1 h", "1 d")), M,
         "وی–ویگنر پس از یک ساعت $"
         + format(-pct_of(dc["ww"]["1 h"], 1.0), ".1f")
         + "$ درصد کمتر، بر پایه جمع‌زنی"),
        ("3.4", "گردش طبیعی پس از یک ساعت: دبی، " + ltr("kg/s")
         + "؛ دمای دیواره کانال داغ، " + ltr("°C")
         + "، قلب ما و ضریب‌های محک",
         m(dc["nc"]["1 h"][1], ".3f") + SEP + m(ww["ours"], ".1f") + " و "
         + m(dc["nc"]["1 h"][5], ".1f"),
         M, "برآورد دستی، بدبینانه؛ آزمایشی برای آن نداریم"),
        ("3.4", "گرم شدن استخر پس از یک ساعت، " + ltr("K/h"),
         m(dc["pool1h"][1], ".3f"), M, "با همه گرمای واپاشی؛ کران بالا: استخر گرما پس نمی‌دهد"),
        ("3.4", "گذرای کند محک، از $12$ مگاوات: ایستایی جریان (ثانیه)؛ قله دوم "
         "دمای سوخت، " + ltr("°C"),
         m(dc["lof"]["core flow passes zero"], ".1f") + SEP
         + m(dc["lof"]["second fuel maximum"], ".1f"), M,
         "دمای میانگین قلب، نه کانال داغ"),
        ("3.5", "گرمایش در مرکز تله شار، " + ltr("W/g")
         + ": اکسید تلوریم؛ اکسید لوتسیم",
         m(dc["heat"]["TeO2"][3], ".2f") + SEP
         + m(dc["heat"]["Lu2O3"][3], ".1f"), M, "$25$ درصد (فرض)"),
        ("3.5", "مرکز هدف تلوریم، " + ltr("°C") + ": هلیم؛ آرگون",
         two(cap["centre"], cap["ar"], ".1f"), M,
         "$\\pm" + format(cap["u"], ".1f") + "$ و $\\pm"
         + format(cap["u_ar"], ".1f") + "$ کلوین"),
        ("3.5", "همان هدف، بدون هیچ گرمای خروجی، در توان کامل: زمان تا دمای "
         "ذوب (ثانیه)",
         m(cap["t_loss"], ".1f"), M, "اگر فقط آب کنار برود، حدود "
         + m(k["t"], ".0f") + "؛ با گرمایش $25$ درصد بیشتر، حدود "
         + m(cap["t_hot"], ".0f")),
        ("3.6", "ضخامت اکسید پس از یک چرخه، " + ltr("µm")
         + ": قلب ما؛ ضریب‌های محک",
         "$" + f"{oo['one']['pawel']:.3f}" + "$ تا $"
         + f"{oo['one']['griess']:.1f}" + "$" + SEP
         + "$" + f"{ob['one']['pawel']:.3f}" + "$ تا $"
         + f"{ob['one']['griess']:.1f}" + "$", M,
         "بازه میان دو رابطه، نه عدم قطعیت"),
        ("3.6", "ضخامت اکسید در پایان عمر سوخت، " + ltr("µm") + ": قلب ما؛ ضریب‌های محک",
         "$" + f"{oo['life']['pawel']:.2f}" + "$ تا $"
         + f"{oo['life']['griess']:.0f}" + "$" + SEP
         + "$" + f"{ob['life']['pawel']:.2f}" + "$ تا $"
         + f"{ob['life']['griess']:.0f}" + "$", M,
         "رابطه گریس برای $\\mathrm{pH}$ میان $5.7$ و $7$؛ هر دو رابطه بیرون از "
         "گستره آزمایش خود"),
        ("3.6", "چگالی شکافت در تخلیه، " + ltr("cm⁻³"), sci(ma["f24"], 3), M,
         "راه فصل @sec-ch19 $" + format(-pct_of(ma["f19"], ma["f24"]), ".1f")
         + "$ درصد کمتر"),
        ("3.6", "کم شدن فاصله دو صفحه (درصد)، بازه: کانال داغ قلب ما؛ "
         "ضریب‌های محک",
         SEP.join("$" + f"{loc[n]['low']:.1f}" + "$ تا $"
                  + f"{loc[n]['high']:.1f}" + "$" for n in ("ours", "bench")),
         M, "با عدد رابطه گریس؛ تورم مغز سوخت از صفر تا "
         + m(ma["swell"], ".2f") + "؛ صفحه میانگین "
         + m(gap["mean plate", "total"], ".1f")),
        ("3.7", "آلومینیم تا سیلیسیم $" + format(ma["si_level"], ".3f")
         + "$ درصد وزنی (سال): تله شار؛ درون قلب",
         two(ma["si"]["flux trap"][2], ma["si"]["in-core"][2], ".1f"), M,
         "زمان رسیدن به $10^{23}$ نوترون حرارتی بر سانتی‌متر مربع، نه پایان "
         "داده‌ها؛ شار نوترون حرارتی محاسبه شده است، نه اندازه‌گیری"),
        ("3.7", "هلیم ۳ بریلیم، " + ltr("pcm")
         + " افزوده پس از $96$؛ $384$ روز خاموشی",
         two(bl["out"][96][4], bl["out"][384][4], ".0f"), M,
         ltr("HFIR") + "، رآکتوری دیگر: " + m(1e3 * bl["hfir"][96], ".0f")
         + " و " + m(1e3 * bl["hfir"][384], ".0f")
         + "؛ نزدیکی دومی تأیید مدل نیست"),
        ("3.7", "زمان رسیدن ردیف جلوی بریلیم به شار انتگرالی فرضی (سال): بدون "
         "تعویض جای ردیف‌ها؛ با یک بار تعویض",
         two(bl["life"], bl["one_swap"], ".1f"), C,
         "شار انتگرالی برنامه‌ریزی فرض ماست"),
    ]
# [end: rows]


SEC = {"3.1": "۳٫۱", "3.2": "۳٫۲", "3.3": "۳٫۳", "3.4": "۳٫۴", "3.5": "۳٫۵",
       "3.6": "۳٫۶", "3.7": "۳٫۷"}


def fragment(rs: list) -> str:
    out = ["<!-- GENERATED by companion/ch24/ds3_cdr.py; do not edit. -->\n\n",
           "| بند | کمیت | مقدار | نوع | توضیح یا عدم قطعیت |\n",
           "|:-:|:------------------|:-------------|:-:|:-------------|\n"]
    out += [f"| {SEC[s]} | {q} | {v} | {t} | {u} |\n" for s, q, v, t, u in rs]
    out.append("\n: عددهای اصلی فصل سه گزارش در یک جدول: قلب رآکتور همایون در ده "
               "مگاوات، مگر جایی که توان دیگری نوشته شده است. «قلب ما» یعنی حالت "
               "مرجع گزارش، با تله شار پر از آب. (ب) یعنی داده منتشرشده محک، (م) "
               "یعنی محاسبه کتاب و (ج) یعنی فرض آموزشی. "
               "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch24-cdr3}\n")
    return "".join(out)


def main():
    rs = rows()
    r = Report()
    r.line("DS-III: chapter 3 of the report, summary (tbl-ch24-cdr3)")
    r.kv("rows in the summary", len(rs))
    for s in SEC:
        r.kv(f"rows in section {s}", sum(1 for x in rs if x[0] == s))
    for name, t in (("benchmark data", B), ("computed", M),
                    ("teaching inputs", C)):
        r.kv(f"rows that are {name}", sum(1 for x in rs if x[3] == t))
    r.save("companion/ch24/expected/ds3_cdr.txt")
    write_fragment("chapters/24/_24-gen-cdr3.qmd", fragment(rs))


if __name__ == "__main__":
    main()
