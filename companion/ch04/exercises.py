"""Chapter 4 exercises and answers (D-006). Every number below is computed.

The answers of the lessons' self-tests live in the chapter summary
(_04-w2-summary.qmd), so no self-check block is written here.

    python companion/ch04/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model
from homayoun.exercises import Exercise, write
import we4_life
import we5_chain3

L_MO, L_TC = inputs.lam_of("Mo-99", "h"), inputs.lam_of("Tc-99m", "h")
L_GE, L_GA = inputs.lam_of("Ge-68", "min"), inputs.lam_of("Ga-68", "min")
L_SR, L_RB = inputs.lam_of("Sr-82", "min"), inputs.lam_of("Rb-82", "min")


FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")
UNIT_FA = {"MBq": "مگابکرل", "min": "دقیقه", "h": "ساعت"}


def f(x, spec=".3g", unit=""):
    """A number for Persian prose: Persian digits and the Persian unit."""
    s = format(x, spec).translate(FA)
    return f"{s} {UNIT_FA[unit]}" if unit else s


def clock(minutes) -> str:
    """Clock time in Persian digits without a leading zero, e.g. ۷:۱۵."""
    return inputs.clock(minutes).lstrip("0").translate(FA)


def feeding_with_scaled_line(e_kev: float, factor: float) -> tuple[float, float]:
    beta, _, gam, _, target = inputs.mo99_scheme()
    base = model.feeding_estimates(beta, gam, target)
    gam2 = [model.Gamma(g.e, g.i * factor if abs(g.e - e_kev) < 0.01 else g.i,
                        g.frm, g.to, g.alpha) for g in gam]
    new = model.feeding_estimates(beta, gam2, target)
    return base, new


def ga_day_best(a_cal_gbq: float):
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    return model.best_schedule(a_cal_gbq * 1000, L_GE, L_GA,
                               data.reg("gen_ge68.eta_el"), dur, y_dc, eta_post,
                               a_inj, inputs.ga_injection_times(),
                               inputs.elution_grid(), 3)


def life_two_patients(a_cal_mbq: float):
    """t_act (days) for one batch that must cover two patients 45 min apart,
    the first injected 5 min after release."""
    dur, y_dc, eta_post, a_inj = inputs.ga_chain()
    dt = data.reg("ga68.injection_interval_min")
    need = a_inj / eta_post * (math.exp(L_GA * 5) + math.exp(L_GA * (5 + dt)))
    phi = y_dc * math.exp(-L_GA * sum(dur))
    k = model.equilibrium_ratio(L_GE, L_GA)
    t_min = model.useful_life(a_cal_mbq, L_GE, need,
                              k_eq=data.reg("gen_ge68.eta_el") * k * phi)
    return need, t_min / 1440.0


def best_t_with_price(price_ext: float, large: bool = False, dpw: int = 5):
    """Best replacement month (searched month by month) and cost per patient
    (EUR) at a given external dose price."""
    key = "a_cal_large_GBq" if large else "a_cal_GBq"
    pkey = "price_generator_large_EUR" if large else "price_generator_EUR"
    rows = we4_life.weekly(data.reg(f"gen_ge68.{key}") * 1000, dpw,
                           we4_life.shelf_weeks())
    wk = data.reg("ga68.weeks_per_year")
    out = []
    for months in range(3, 19):
        part = rows[:math.floor(months * 365.25 / 12 / 7)]
        mean = lambda i: sum(x[i] * dpw for x in part) / len(part) * wk  # noqa: E731
        c = model.replacement_cost(data.reg(f"econ04.{pkey}"),
                                   months, mean(3), mean(2) - mean(3), mean(4),
                                   data.reg("econ04.cost_per_batch_EUR"), price_ext)
        out.append((months, c["per_patient"]))
    return min(out, key=lambda x: x[1])


def build():
    ex = []
    # ---------------- level 1
    l64 = inputs.lam_of("Cu-64", "h")
    b_m = inputs.br("Cu-64", "B-")
    all_day = 1 - math.exp(-l64 * 24)
    ex.append(Exercise(1, r"$^{64}\mathrm{Cu}$ سه راه برای واپاشی دارد: گیراندازی الکترون، پوزیترون و بتای منفی. از هر صد "
                          r"اتم امروز، چند اتم تا همین ساعت فردا با بتای منفی واپاشی می‌کند؟ نیمه‌عمر و نسبت انشعاب در پیوست "
                          r"@sec-app-c است.",
                       rf"{f(100 * b_m * all_day, '.0f')} تا. در یک روز {f(100 * all_day, '.0f')} درصد همه اتم‌ها واپاشی "
                       rf"می‌کنند و {f(100 * b_m, '.1f')} درصد آن‌ها از این راه. در نمایی، ثابت واپاشی **کل** را می‌گذاریم، چون "
                       r"هر سه راه از تعداد همان هسته‌ها کم می‌کنند (@sec-ch04-b-branching)."))
    tm_ga = model.t_max_daughter(L_GE, L_GA) / 60
    tm_rb = model.t_max_daughter(L_SR, L_RB)
    f7 = float(model.approach_fraction(L_GE, L_GA, 7 * 60.0))
    ex.append(Exercise(1, r"همکاری می‌خواهد هر ستون را درست در $t_\mathrm{max}$ بشوید. این زمان را برای ستون گالیم و ستون "
                          r"روبیدیم حساب کنید. بعد او را منصرف کنید.",
                       rf"{f(tm_ga, '.1f', 'h')} و {f(tm_rb, '.1f', 'min')}. ولی ستون گالیم پس از هفت ساعت "
                       rf"{f(100 * f7, '.1f')} درصد پر است. با هفت ساعت انتظار بیشتر، فعالیت فقط حدود {f(100 * (1 - f7), '.1f')} درصد زیاد می‌شود و "
                       r"در همان هفت ساعت می‌شد با یک شویش دیگر به چند بیمار رسید. بیشینه واقعی است، ولی فعالیت نزدیک آن آن‌قدر کم تغییر می‌کند که صبر کردن ارزشی ندارد."))
    ex.append(Exercise(1, r"بی هیچ عددی: فقط با آهنگ تولید و آهنگ واپاشی دختر در @fig-ch04-tanks توضیح دهید چرا سه رژیم وجود دارد: تعادل گذرا، تعادل دیرپا و عدم "
                          r"تعادل. چرا هیچ‌کس از رژیم سوم ژنراتور نمی‌سازد؟",
                       r"اگر مادر چند برابر پرعمرتر از دختر باشد، آهنگ واپاشی دختر پس از مدتی با کمی تأخیر از آهنگ تولید آن پیروی می‌کند و هر دو با نیمه‌عمر مادر کم "
                       r"می‌شوند. نسبت دو فعالیت ثابت می‌ماند: تعادل گذرا. اگر مادر بسیار پرعمرتر باشد، آهنگ تولید عملاً ثابت است و تعداد "
                       r"هسته‌های دختر تا جایی زیاد می‌شود که آهنگ واپاشی برابر آهنگ تولید شود: تعادل دیرپا. اگر مادر کم‌عمرتر باشد، زود تمام "
                       r"می‌شود و پس از آن دختر با نیمه‌عمر خودش واپاشی می‌کند: عدم تعادل. ژنراتور را باید بارها شست، پس باید پیش از هر شویش هنوز هسته مادر روی ستون مانده "
                       r"باشد (@sec-ch04-e-noeq)."))
    # ---------------- level 2
    a1 = 1000.0
    eta = data.reg("gen_ge68.eta_el")
    a2_eq = model.column_equilibrium(a1, L_GE, L_GA)
    a2_150 = model.ingrowth_after_elution(a1, (1 - eta) * a2_eq, L_GE, L_GA, 150.0)
    a2_150c = model.ingrowth_after_elution(a1, 0.0, L_GE, L_GA, 150.0)
    ex.append(Exercise(2, rf"روی ستونی ۱۰۰۰ مگابکرل ژرمانیم هست و ستون پر است. نگار آن را می‌شوید و {f(100 * eta, '.0f')} درصد "
                          r"گالیم بیرون می‌آید. شویش بعدی دو ساعت و نیم دیگر است. در آن لحظه فعالیت گالیم روی ستون چقدر است؟ اگر بازده شویش "
                          r"صد درصد بود چقدر می‌شد؟",
                       rf"{f(a2_150, '.0f', 'MBq')}، و پس از شویش کامل {f(a2_150c, '.0f', 'MBq')}. اختلاف این دو، گالیمی است که از شویش اول روی ستون مانده "
                       r"و خودش هم دو ساعت و نیم واپاشی کرده است (@eq-ch04-bateman2)."))
    rs3, _ = model.periodic_ratio(L_GE, L_GA, 1.0, eta, 180.0)
    rs3c, _ = model.periodic_ratio(L_GE, L_GA, 1.0, 1.0, 180.0)
    ex.append(Exercise(2, r"همان ستون را هر سه ساعت می‌شویند، روزها پشت سر هم. پیش از هر شویش، فعالیت گالیم روی ستون چه کسری از فعالیت ژرمانیم است؟ "
                          r"اگر شویش کامل بود چطور؟ پیش از شویش روی کدام ستون گالیم بیشتری هست، و شویه کدام فعالیت بیشتری دارد؟",
                       rf"{f(rs3, '.3f')} در برابر {f(rs3c, '.3f')} (@eq-ch04-periodic). روی ستون با شویش ناقص گالیم بیشتری هست، چون "
                       rf"بخشی از گالیم شویش قبلی هنوز روی آن است. ولی فعالیت هر شویه آن فقط {f(eta * rs3, '.3f')} برابر فعالیت ژرمانیم است و با شویش کامل "
                       rf"{f(rs3c, '.3f')} برابر. آنچه به کار می‌آید فعالیت شویه است، نه فعالیت روی ستون."))
    rb30 = math.exp(-L_SR * 30 * 1440)
    f3 = float(model.approach_fraction(L_SR, L_RB, 3.0))
    ex.append(Exercise(2, r"سی روز از تحویل ژنراتور روبیدیم گذشته است. فعالیت شویه امروز چه کسری از فعالیت شویه روز اول است، اگر هر دو بار "
                          r"ستون پر باشد؟ بیمار دوم فقط سه دقیقه پس از یک شویش کامل تزریق می‌شود. فعالیت شویه او چه کسری از فعالیت شویه روز اول است؟",
                       rf"{f(rb30, '.3f')}. ستون در سه دقیقه فقط تا کسر {f(f3, '.3f')} پر می‌شود، پس کسر برای بیمار دوم "
                       rf"{f(rb30, '.3f')} × {f(f3, '.3f')} = {f(rb30 * f3, '.3f')} است. عدد اول را نیمه‌عمر مادر تعیین می‌کند و "
                       r"دومی را نیمه‌عمر دختر (@eq-ch04-regrowth)."))
    base, new = feeding_with_scaled_line(777.921, 1.10)
    ex.append(Exercise(2, r"ارزیابی تازه‌ای می‌گوید شدت گذار ۷۷۷٫۹ کیلوالکترون‌ولت ده درصد بیشتر از مقدار جدول ماست. دو "
                          r"راه @tbl-ch04-three را تکرار کنید: جمع ورودی‌های تراز $^{99m}\mathrm{Tc}$، و احتمال رسیدن تراز به تراز. جواب کدام بیشتر عوض می‌شود و "
                          r"چرا؟",
                       rf"جمع ورودی‌ها از {f(base['inflow'], '.2f')} به {f(new['inflow'], '.2f')} می‌رسد و احتمال رسیدن از "
                       rf"{f(base['propagated'], '.2f')} به {f(new['propagated'], '.2f')}. در راه اول خود شدت این گذار در جمع می‌آید. "
                       r"در راه دوم فقط **سهم این گذار از همه گذارهای خروجی** تراز ۹۲۰٫۶ به کار می‌رود، و وقتی یک گذار پرشمارتر شود جمع آن "
                       r"گذارها هم بزرگ‌تر می‌شود (@eq-ch04-reach). وقتی اختلاف دو جواب زیاد می‌شود، داده تازه با بقیه جدول "
                       r"کمتر سازگار است."))
    # ---------------- level 3
    s, el, bt = ga_day_best(data.reg("gen_ge68.a_cal_large_GBq"))
    ex.append(Exercise(3, r"مثال @exm-ch04-we2 را با ژنراتور ۳٫۷۰ گیگابکرلی تکرار کنید. سه شویش به چند بیمار می‌رسد؟ پیش از حساب "
                          r"حدس بزنید: اگر فعالیت ژنراتور دو برابر شود، تعداد بیمار هم دو برابر می‌شود؟",
                       rf"به هر {f(len(s), 'd')} بیمار، با شویش در ساعت‌های "
                       + "، ".join(clock(e) for e in el) +
                       r". تعداد بیمار هر سری حداکثر یک نفر زیاد می‌شود، نه دو برابر. ولی همین کافی است تا بیماری که در مثال بدون دوز ماند هم تزریق شود."))
    b = inputs.b_mo_tc()
    n = we5_chain3.analytic(np.array([96.0]), b, inputs.br("Tc-99m", "IT"))
    r96 = float(n[2][0] / n[1][0])
    ex.append(Exercise(3, r"ژنراتور تکنسیم در یک تعطیلات بلند، چهار شبانه‌روز پس از یک شویش کامل، دست نخورده است. روی ستون برای هر اتم "
                          r"$^{99m}\mathrm{Tc}$ چند اتم $^{99}\mathrm{Tc}$ جمع شده است؟ از هر صد اتم تکنسیم چند اتم $^{99m}\mathrm{Tc}$ است و در "
                          r"تصویربرداری به کار می‌آید؟",
                       rf"نزدیک {f(r96, '.0f')} اتم برای هر اتم $^{{99m}}\mathrm{{Tc}}$، پس {f(100 / (1 + r96), '.0f')} اتم از صد اتم (@eq-ch04-three). در "
                       r"نشان‌دارسازی، اتم‌های $^{99}\mathrm{Tc}$ و $^{99m}\mathrm{Tc}$ از نظر شیمی یکسان‌اند و برای پیوند با همان مولکول‌ها رقابت می‌کنند."))
    l, lm = inputs.lam_of("Lu-177", "d"), inputs.lam_of("Lu-177m", "d")
    r0 = data.reg("chains04.lu177m_ratio_eob")
    r21 = float(model.ratio_growth(r0, l, lm, 21))
    lg = inputs.lam_of("Ge-68", "d")
    t4 = model.storage_time([1.0, 1.0], [lg, lg], 1e-4) / 365.25
    ex.append(Exercise(3, r"در یک انبار، فعالیت دو بسته را دو نیمه‌عمر متفاوت تعیین می‌کند. نسبت فعالیت ایزومر لوتسیم به لوتسیم ۱۷۷ در پایان تابش ۲ در ده‌هزار است. سه هفته "
                          r"بعد چقدر است؟ و ستون گالیم مصرف‌شده باید چند سال بماند تا فعالیتش به یک ده‌هزارم برسد؟",
                       rf"{f(r21 * 1e4, '.0f')} در ده‌هزار، یعنی {f(r21 / r0, '.1f')} برابر (@eq-ch04-impurity). ستون: "
                       rf"{f(t4, '.2f')} سال. این $\log_2 10^4={math.log2(1e4):.1f}$ نیمه‌عمر **ژرمانیم** است. در تعادل، فعالیت گالیم هم با "
                       r"نیمه‌عمر ژرمانیم کم می‌شود."))
    assert abs(r0 - 2e-4) < 1e-12, r0
    g2 = math.exp((L_GA - L_GE) * 120.0)
    ex.append(Exercise(3, r"آزمایشگاه نسبت نشت یک شویه گالیم را دو ساعت پس از شویش اندازه می‌گیرد: ۳۰ در میلیون. مقداری که باید با آن "
                          r"مقایسه شود برای «لحظه شویش» نوشته شده است. کدام عدد را مقایسه می‌کنید؟ در یک جمله به همکارتان "
                          r"بگویید چرا «نشت ۳۰ در میلیون» نتیجه کاملی نیست.",
                       rf"{f(30 / g2, '.1f')} در میلیون، چون در دو ساعت فعالیت گالیم بر {f(g2, '.2f')} تقسیم شده و فعالیت ژرمانیم "
                       r"عملاً ثابت مانده است (@eq-ch04-breakthrough). نسبت نشت با زمان عوض می‌شود و بدون زمان مرجع معنا ندارد."))
    # ---------------- level 4
    need2, t_act = life_two_patients(1110.0)
    need2b, t_actb = life_two_patients(data.reg("gen_ge68.a_cal_large_GBq") * 1000)
    ex.append(Exercise(4, r"هر سری از ستونی پر گرفته می‌شود و باید برای دو بیمار با ۴۵ دقیقه فاصله کافی باشد. بیمار اول پنج دقیقه پس از آماده شدن سری تزریق می‌شود. "
                          r"کوچک‌ترین ژنراتور بازار ۱٫۱۱ گیگابکرل ژرمانیم دارد و بزرگ‌ترین ۳٫۷۰. هر کدام تا چند روز برای این کار کافی است؟ "
                          r"چرا نسبت عمر مفید دو ژنراتور با نسبت فعالیت آن‌ها برابر نیست؟",
                       rf"سری باید در لحظه آماده شدن {f(need2, '.0f', 'MBq')} فعالیت داشته باشد. ژنراتور کوچک {f(t_act, '.0f')} روز کافی است و ژنراتور بزرگ "
                       rf"{f(t_actb, '.0f')} روز. عمر مفید ژنراتور بزرگ به اندازه $\log_2(3.70/1.11)={math.log2(3.70 / 1.11):.2f}$ نیمه‌عمر مادر "
                       r"**بیشتر** است: نسبت دو فعالیت، اختلاف دو عمر را تعیین می‌کند، نه نسبت آن‌ها را (@eq-ch04-life). ژنراتوری که فعالیتش روز اول درست به اندازه "
                       r"نیاز باشد، فردا کافی نیست."))
    ex.append(Exercise(4, r"مدیر پردیس یک صفحه می‌خواهد: سیاست تأمین گالیم. فعالیت ژنراتور، روزهای گالیم در هفته، زمان تعویض، تأمین پشتیبان و "
                          r"محل نگهداری ستون مصرف‌شده را پیشنهاد کنید. کنار هر پیشنهاد بنویسید بر چه فرضی تکیه دارد و چه کسی باید پیش "
                          r"از قرارداد درستی آن فرض را بررسی کند.",
                       r"معیار یک پاسخ خوب: هزینه بر **همه** بیماران تقسیم شده است، نه فقط بر بیمارانی که ژنراتور به آن‌ها می‌رسد (مثال @exm-ch04-we4). کنار زمان "
                       r"تعویض نوشته شده است که در چه بازه‌ای هزینه تقریباً ثابت می‌ماند (مثال @exm-ch04-replace). برای روزی که ژنراتور نرسد "
                       r"تأمین پشتیبان هست (فصل @sec-ch05). ستون مصرف‌شده یا به سازنده برمی‌گردد یا برایش جای نگهداری چندساله هست "
                       r"(مثال @exm-ch04-storage). و برای دست‌کم سه فرض مسئول تعیین شده است: قیمت‌ها، فاصله نوبت‌ها، و تغییر نشت و بازده شویش با "
                       r"سن ستون.", design=True))
    ex.append(Exercise(4, r"در مدل ستون ما مقدار یک کمیت را نمی‌دانیم: بازده شویش، که ثابت فرضش کردیم. نخستین ژنراتور پردیس رسیده "
                          r"است. با اندازه‌گیری‌هایی که واحد هر روز **به هر حال** انجام می‌دهد، چطور می‌فهمید این فرض درست است؟ با چه "
                          r"نتیجه‌ای مدل رد می‌شود؟",
                       r"معیار: برای هر شویش سه چیز ثبت می‌شود: ساعت آن، ساعت شویش قبلی و فعالیت شویه با زمان اندازه‌گیری. "
                       r"فعالیت گالیم روی ستون را از برچسب و @eq-ch04-bateman2 حساب می‌کنیم. فعالیت اندازه‌گیری‌شده شویه تقسیم بر آن، $\eta$ همان شویش است. "
                       r"فاصله شویش‌ها در برنامه بیماران خودبه‌خود گوناگون است، پس آزمایش جدا لازم نیست. مدل رد می‌شود اگر $\eta$ با فاصله شویش‌ها "
                       r"یا با سن ستون تغییر منظمی داشته باشد که از عدم قطعیت دستگاه بزرگ‌تر است (فصل @sec-ch30). توافق با جدول "
                       r"برچسب کافی نیست؛ دلیلش در مثال @exm-ch04-label آمده است. برنامه شویش را هم برچسب و داروخانه تعیین می‌کنند، "
                       r"نه این مدل.", design=True))
    # ---------------- level 5
    tb, cb = best_t_with_price(600.0, True, 2)
    t9, c9 = best_t_with_price(data.reg("econ04.price_external_dose_EUR"), True, 2)
    ex.append(Exercise(5, r"مرکزی در همسایگی پردیس پیشنهاد داده است دوز آماده را ۶۰۰ یورو بفروشد، نه ۹۰۰. در مثال @exm-ch04-replace، برای ژنراتور "
                          r"بزرگ با دو روز در هفته، بهترین زمان تعویض و هزینه هر بیمار چه می‌شود؟ (برای هر ماه جدا حساب کنید.) چرا همین پیشنهاد برای برنامه "
                          r"پنج‌روزه هیچ چیز را عوض نمی‌کند؟ و پیش از امضا چه چیزی را از آن مرکز می‌پرسید؟",
                       rf"از هر {f(t9, 'd')} ماه و {f(c9, '.0f')} یورو به هر {f(tb, 'd')} ماه و {f(cb, '.0f')} یورو. وقتی دوز خریداری‌شده "
                       r"ارزان‌تر شود، نگه داشتن ستون تا زمان بلندتر به‌صرفه است. ژنراتور برنامه پنج‌روزه در تمام عمر قفسه‌ای به همه بیماران "
                       r"می‌رسد، پس این برنامه دوزی نمی‌خرد (مثال @exm-ch04-we4). از آن مرکز بپرسید در چند درصد روزها سر ساعت "
                       r"تحویل داده است. دوزی که سر وقت نرسد به کار بیمار نمی‌آید، و این پرسش فصل @sec-ch05 است.", design=True))
    return ex


if __name__ == "__main__":
    write(4, "واپاشی، زنجیره‌های واپاشی و ژنراتورهای رادیونوکلئیدی",
          "پانزده تمرین، از یک تقسیم ساده تا یک تصمیم خرید. سطح‌های ۱ و ۲ با ماشین‌حساب حل می‌شوند. از سطح ۳ به بعد برنامه‌های "
          "فصل کمکتان می‌کنند. تمرین‌های «طراحی باز» یک پاسخ درست ندارند؛ معیار پاسخ خوب، کنار پاسخ بقیه، در پیوست "
          "@sec-app-g است.",
          build(), [])
