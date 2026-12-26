"""DS-IV: the data table the reader starts from (tbl-ch31-ds4-inputs).

Every value is read by name from its owner chapter through ds4_prod and
ds4_basis. Called from ds4_ledger.py.

Writes expected/ds4_inputs.txt and chapters/31/_31-gen-ds4-inputs.qmd.
"""
from __future__ import annotations

import common as c  # noqa: F401
from ds4_lib import NL, Report, data, fa, val, write_fragment
import ds4_basis as B
import ds4_prod as P

SEP = "؛ "


def m(x: float, spec: str) -> str:
    return f"${x:{spec}}$"


def ltr(text: str) -> str:
    return f"[{text}]{{.ltr}}"


def sci(x: float, d: int = 3) -> str:
    a, b = f"{x:.{d}e}".split("e")
    return f"${a}\\times10^{{{int(b)}}}$"


# [start: rows]
def rows() -> list:
    """(task, quantity, value, where to look)."""
    s, ht, fi, v = P.solve(), B.heating(), B.fission(), B.vial()
    nd, bm, dy, lu, al, cb = (s[k] for k in ("nd", "bm", "day", "lu", "al", "cb"))
    a0 = c.reg("allocation")
    p, uA = nd["parts"], ltr("GBq/µA")
    st, ho, sp = al["step"], al["hot"], al["spread"]
    return [
        (1, "$^{18}\\mathrm F$ سه ویال هنگام حرکت، ساعت $11{:}30$",
         f"{m(nd['disp'], '.2f')} گیگابکرل", "@exm-ch01-we4"),
        (1, "بازده انتقال؛ بازده سنتز، تصحیح‌شده برای واپاشی؛ کسر مانده پس از "
         "نمونه کنترل کیفیت", SEP.join((m(p[0], ".2f"), m(p[1], ".4f"),
                                        m(p[2], ".2f"))), "@sec-ch01-e-chain"),
        (1, "نیمه‌عمر: $^{18}\\mathrm F$؛ $^{64}\\mathrm{Cu}$؛ "
         "$^{177}\\mathrm{Lu}$", f"{m(bm['t12'], '.2f')} دقیقه{SEP}"
         f"{m(nd['cu_t12'], '.2f')} ساعت{SEP}{m(v['t_lu'], '.3f')} روز",
         "@sec-ch03"),
        (1, "$^{64}\\mathrm{Cu}$ پژوهشی: دوز در هفته؛ فعالیت هر دوز هنگام تحویل؛ بازده "
         "فرایند (هر سه فرض)", f"{m(nd['cu_doses'], '.0f')}{SEP}"
         f"{m(nd['cu_dose'], '.3f')} گیگابکرل{SEP}{m(nd['cu_eta'], '.2f')}",
         "@sec-ch26-h-demand"),
        (1, "$^{177}\\mathrm{Lu}$: دوز در سال؛ فعالیت هر دوز هنگام تحویل؛ بازده فرایند",
         f"{m(nd['lu_doses'], '.0f')}{SEP}{m(nd['lu_dose'], '.1f')} "
         f"گیگابکرل{SEP}{m(nd['lu_eta'], '.2f')}", "@sec-ch26-h-demand"),
        (1, "فعالیت ویژه $^{64}\\mathrm{Cu}$، کسری از سقف بی‌حامل: سیکلوترون؛ "
         "رآکتور", f"{m(nd['sa_cy'], '.3f')}{SEP}{sci(nd['sa_re'], 2)}",
         "@sec-ch29-d-cu64، @sec-ch25-i-cu64"),
        (2, "بازده اشباع $^{18}\\mathrm F$، انرژی پروتون در آب: فصل @sec-ch29؛ "
         "فصل @sec-ch28", f"{m(bm['sat']['Ch 29'] / bm['i'], '.3f')} {uA} با "
         f"{m(dy['e_w'], '.2f')} {ltr('MeV')}{SEP}"
         f"{m(bm['sat']['Ch 28 no foil'] / bm['i'], '.3f')} با $18$",
         "@sec-ch29-c-liquid، @sec-ch28-g-yield"),
        (2, "عدد راهنمای آژانس: فعالیت یک هدف پس از یک ساعت، با $50$ میکروآمپر و "
         "پروتون $14$ تا $19$ " + ltr("MeV"), f"{m(bm['guide'], '.1f')} "
         "گیگابکرل", "@sec-ch01، @sec-ch28-g-yield"),
        (2, "بازده اشباع $^{64}\\mathrm{Cu}$؛ پنجره انرژی پرتو",
         f"{m(bm['satcu'] / bm['icu'], '.3f')} {uA}{SEP}"
         f"{m(dy['ein'], '.1f')} تا {m(dy['eout'], '.1f')} {ltr('MeV')}",
         "@tbl-ch29-windows"),
        (2, "جریان باریکه: هدف آب؛ هدف نیکل", f"{m(bm['i'], '.0f')}{SEP}"
         f"{m(bm['icu'], '.0f')} {ltr('µA')}", "@sec-ch28-g-sat"),
        (3, "سه سری ساخت $^{18}\\mathrm F$ روز تمرین: فعالیت در پایان بمباران، و "
         "ساعت آن", f"$9.0$ گیگابکرل در $6{{:}}40${SEP}$7.2$ در $9{{:}}40${SEP}"
         f"{m(nd['eob1'], '.1f')} در $10{{:}}00$", "@sec-ch01-g-batch"),
        (3, "سری بیمارستان‌ها اگر بیمارستان ج دو بیمار بیشتر داشته باشد",
         f"{m(dy['more'], '.1f')} گیگابکرل", "@exm-ch01-we4"),
        (4, "آهنگ گیراندازی هر $^{176}\\mathrm{Lu}$ در تله شار، هدف نازک؛ آهنگ "
         "سوختن $^{177}\\mathrm{Lu}$؛ ثابت واپاشی آن، $\\lambda$", SEP.join((
             sci(lu["r"]), sci(lu["burn"]), sci(lu["lam"], 4)))
         + " " + ltr("s⁻¹"), "@tbl-ch25-handover"),
        (4, "اتم‌های $^{176}\\mathrm{Lu}$ در $10$ میلی‌گرم لوتسیم با غنای $60$ "
         "درصد؛ ضریب آهنگ هدف، $S$؛ ضریب آرایه، $a_4$", SEP.join((sci(lu["n0"]), m(lu["s"], ".4f"),
                                       m(lu["a4"], ".4f"))),
         "@tbl-ch26-i-targets"),
        (4, "زمان تابش؛ زمان از پایان تابش تا تحویل؛ زمان تخلیه و بارگذاری",
         f"$7$ روز{SEP}$60$ ساعت{SEP}$1$ روز", "@sec-ch25-c-delivery، "
         "@sec-ch26-h-capacity"),
        (4, "تعداد جایگاه در تله شار؛ طول چرخه گرم؛ چرخه گرم در سال",
         f"$12${SEP}{m(cb['fpd_hot'], '.2f')} روز{SEP}"
         f"{m(cb['cpy_hot'], '.3f')}", "@sec-ch26-h-capacity، "
         "@sec-ch18-zz-ds2"),
        (4, "گرمایش اکسید لوتسیم در مرکز تله شار، با غنای $80$ درصد و خودحفاظی "
         f"{m(ht['ss23'], '.3f')}: فوتون؛ نوترون؛ واکنش‌های خود هدف", SEP.join((
             m(ht["lu"][0], ".2f"), m(ht["lu"][1], ".2f"),
             m(ht["lu"][2], ".2f"))) + " " + ltr("W/g"), "@tbl-ch23-sources"),
        (4, "آهنگ گیراندازی هر $^{176}\\mathrm{Lu}$ که سهم واکنش‌ها با آن حساب شده "
         "است؛ شار مرکز تله شار، تقسیم بر میانگین تله",
         f"{sci(ht['r23'], 2)} {ltr('s⁻¹')}{SEP}{m(ht['up'], '.2f')}",
         "@exm-ch23-lu"),
        (5, "$^{99}\\mathrm{Mo}$ به ازای هر مگاوات توان شکافت در هدف‌ها، پس از "
         "$5$ روز تابش؛ ضریب تبدیل به کوری شش‌روزه با $12$ ساعت تأخیر",
         f"{m(fi['eob_per_MW'], '.0f')} کوری{SEP}{m(fi['f12'], '.4f')}",
         "@tbl-ch27-handover"),
        (5, "تقاضای جهان در پایان سال ۲۰۲۲", f"{m(fi['dem'], '.0f')} کوری "
         "شش‌روزه در هفته", "@sec-ch27-f-demand"),
        (5, "یک کپسول با $5$ گرم مولیبدن طبیعی در تله شار، پس از $7$ روز تابش",
         f"{m(fi['a_eob_ci'], '.2f')} کوری", "@sec-ch25-i-mo99"),
        (6, "$^{13}\\mathrm N$ پس از یک ساعت با $50$ میکروآمپر؛ نیمه‌عمر",
         f"{m(v['n1h'], '.2f')} گیگابکرل{SEP}{m(v['t_n'], '.2f')} دقیقه",
         "@sec-ch29-c-liquid"),
        (6, "نسبت فعالیت $^{177\\mathrm m}\\mathrm{Lu}$ به "
         "$^{177}\\mathrm{Lu}$ در پایان تابش؛ نیمه‌عمر "
         "$^{177\\mathrm m}\\mathrm{Lu}$؛ حد آشکارسازی همین نسبت، برای نمونه $1$ "
         "مگابکرلی و $3600$ ثانیه شمارش",
         f"{sci(v['m0'], 3)}{SEP}{m(v['t_m'], '.1f')} روز{SEP}"
         f"{sci(v['lim'], 2)}", "@sec-ch25-g-isomer، @sec-ch30-e-mda"),
        (6, "عدم قطعیت استاندارد نسبی دزکالیبراتور، برای ویال $^{18}\\mathrm F$",
         f"{m(100 * v['u_dc'], '.3f')} درصد", "@tbl-ch30-dcbudget"),
        (6, "ویال $^{177}\\mathrm{Lu}$ فصل @sec-ch30 با دو دستگاه: دزکالیبراتور پیش از "
         "تصحیح جای ویال؛ پس از تصحیح؛ آشکارساز ژرمانیم (همه با $k=1$)", SEP.join(
             f"${a:.3f}\\pm{b:.4f}$" for a, b in (
                 (v["dc0"], v["udc0"]), (v["dc1"], v["udc1"]), (v["hp"], v["uhp"])))
         + " گیگابکرل",
         "@sec-ch30-h-report"),
        (7, "جایگاه آزاد در ردیف گرافیت؛ نیاز سالانه سیلیکون؛ نیاز سالانه "
         "تحلیل؛ تقاضای لوله باریکه",
         f"{m(st['p_av'], '.0f')}{SEP}"
         f"{m(float(a0['ntd_demand_t_per_year']), '.0f')} تن{SEP}"
         f"{m(float(a0['naa_demand_batches_per_year']), '.0f')} سری تحلیل{SEP}"
         "حداکثر $2$ لوله",
         "@sec-ch31-g-model"),
        (7, f"چرخه {m(cb['fpd40'], '.2f')} روزه، {m(cb['cpy40'], '.3f')} بار در "
         "سال: سیلیکون و تحلیل در هر جایگاه-چرخه",
         f"{m(st['kg'], '.1f')} کیلوگرم{SEP}{m(st['batches'], '.1f')} سری تحلیل",
         "@sec-ch31-g-model"),
        (7, f"چرخه گرم {m(cb['fpd_hot'], '.2f')} روزه، "
         f"{m(cb['cpy_hot'], '.3f')} بار در سال: سیلیکون و تحلیل در هر "
         "جایگاه-چرخه",
         f"{m(ho['kg'], '.1f')} کیلوگرم{SEP}{m(ho['batches'], '.1f')} سری تحلیل",
         "همین کارگاه"),
        (7, "ارزش نسبی: هر کیلوگرم سیلیکون؛ هر سری تحلیل؛ هر لوله باریکه در "
         "هر چرخه $40.14$ روزه", f"$1${SEP}$40${SEP}{m(s['tube'], '.0f')}",
         "@tbl-ch31-handover، فرض"),
    ]
# [end: rows]


def main():
    rs = rows()
    r = Report()
    r.line("DS-IV data table: rows per task")
    for k in range(1, 9):
        n = sum(1 for x in rs if x[0] == k)
        if n:
            r.kv(f"task {k}", n, "d")
    r.save("companion/ch31/expected/ds4_inputs.txt")
    out = ["<!-- GENERATED by companion/ch31/ds4_inputs.py; do not edit. -->",
           "", "| کار | کمیت | مقدار | از کجا |",
           "|:-:|:--------------------|:----------------|:----------|"]
    last = 0
    for k, q, v, w in rs:
        out.append(f"| {fa(k) if k != last else ''} | {q} | {v} | {w} |")
        last = k
    out += ["", ": داده‌های کارگاه چهار. هر سطر را فصل مالکش ساخته است، جز "
            "سطر چرخه گرم کار ۷ که حساب همین کارگاه است. نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch31-ds4-inputs}", ""]
    write_fragment("chapters/31/_31-gen-ds4-inputs.qmd", NL.join(out))


if __name__ == "__main__":
    main()
