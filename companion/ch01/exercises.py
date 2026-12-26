"""Chapter 1 exercises and answers (D-006). Every number below is computed.

    python companion/ch01/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import Stage, back_calculate
from homayoun.exercises import Exercise, write
import we4_overfill
import we5_mc
import we2_batches

FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")
UNIT_FA = {"MBq": "مگابکرل", "GBq": "گیگابکرل", "min": "دقیقه", "h": "ساعت"}
LAM = math.log(2) / TH


def f(x, spec=".3g", unit=""):
    """A number for Persian prose: Persian digits and the Persian unit."""
    s = format(x, spec).translate(FA)
    return f"{s} {UNIT_FA[unit]}" if unit else s


def chain(a_inj, ndc, t_s, t_tr, wait):
    eta_dc = model.to_decay_corrected(ndc, t_s, TH)
    st = [Stage("transfer", data.reg("fdg.transfer_min"), data.reg("fdg.transfer_eff")),
          Stage("synthesis", t_s, eta_dc),
          Stage("qc", data.reg("fdg.qc_min"), data.reg("fdg.qc_eff")),
          Stage("dispatch", data.reg("fdg.dispatch_min")),
          Stage("transport", t_tr), Stage("wait", wait),
          Stage("syringe", 0.0, data.reg("fdg.syringe_eff"))]
    return back_calculate(a_inj, st, TH)


def best_split():
    """Exercise 14: best split point and second-batch timing for the WE 1-2 day."""
    n, dt = we2_batches.patients_per_day()
    t0 = inputs.hhmm(data.reg("pet.first_injection"))
    times = model.schedule(t0, n, dt)
    a = data.reg("fdg.admin_activity_MBq") / 1000
    eta_post = data.reg("fdg.qc_eff") * data.reg("fdg.syringe_eff")
    lead = data.reg("fdg.qc_min") + data.reg("fdg.onsite_transfer_min")
    pre = inputs.stages_eob_to_release()[:2]
    from homayoun.decay import chain_factor
    fpre = chain_factor(pre, TH)
    totals = []
    for k in range(1, n):
        tot = 0.0
        for g in (times[:k], times[k:]):
            tot += model.batch_need(g, a, g[0] - lead, TH, eta_post) / fpre
        totals.append((k, tot))
    low = min(t for _, t in totals)
    ties = [k for k, t in totals if t - low < 1e-9 * low]
    return n, ties, low


def mc_width(fixed: dict, t: int = 9):
    """Exercise 15: P10-P90 width in year t+1 with some inputs held at the mode."""
    rng = np.random.default_rng(1)
    u = rng.random((6, we5_mc.N_SAMPLES))
    keys = ["mc_incidence_mult", "mc_fraction_mult", "mc_scans_mult",
            "mc_population_growth", "mc_start_fraction", "mc_adoption_rate"]
    vals = []
    for i, k in enumerate(keys):
        a, c, b = data.reg(f"epi.{k}")
        vals.append(np.full(we5_mc.N_SAMPLES, c) if k in fixed else model.tri_sample(a, c, b, u[i]))
    need0 = sum(v for _, v in model.epi_scans(data.reg("campus.catchment_population"),
                                              inputs.indications()))
    n = need0 * vals[0] * vals[1] * vals[2] * (1 + vals[3]) ** t \
        / (1 + (1 / vals[4] - 1) * np.exp(-vals[5] * t))
    p10, p90 = np.percentile(n, [10, 90])
    return p90 - p10


def build():
    ex = []
    # ---------------- level 1
    ex.append(Exercise(1, r"برچسب یک ردیاب آمریکایی [10 mCi]{.ltr} می‌گوید. این چند مگابکرل است؟ بعد به مدیر توضیح دهید: "
                          r"چرا ده دقیقه صرفه‌جویی در جاده، فعالیت لازم را همان‌قدر کم می‌کند که ده دقیقه در کنترل کیفیت، ولی "
                          r"یک واحد درصد بازده انتقال آن را به اندازه یک واحد درصد بازده سنتز کم نمی‌کند؟",
                       f"{f(10 * 37, '.0f', 'MBq')}، " r"چون $1\ \mathrm{mCi}=37\ \mathrm{MBq}$. "
                       r"از زمان‌ها فقط جمعشان در زنجیره می‌ماند، پس هر دقیقه در هر گام، فعالیت لازم را به نسبت $\lambda$ تغییر می‌دهد. "
                       r"ولی اثر نسبی هر کسر عبوری $1/\eta_i$ است و به خود آن گام بستگی دارد. کسر عبوری سنتز کوچک‌تر "
                       r"است، پس هر واحد درصد آن اثر بیشتری دارد (@eq-ch01-sens)."))
    frac = math.exp(-LAM * 120)
    ex.append(Exercise(1, r"سرنگ $^{18}\mathrm{F}$ دو ساعت در ترافیک مانده است. چه کسری از فعالیتش باقی است؟ اول حدس "
                          r"بزنید، بعد حساب کنید.",
                       r"کمی بیش از یک نیمه‌عمر گذشته، پس باید کمی کمتر از نصف باشد: $e^{-\lambda\,120}$ = "
                       f"{f(frac, '.3f')}."))
    h_sc, h_ga = data.half_life("Sc-44", "h"), data.half_life("Ga-66", "h")
    t_sc, t_ga = h_sc * math.log2(10), h_ga * math.log2(10)
    ex.append(Exercise(1, r"دو هسته پوزیترون‌زا در فهرست پردیس نیستند: $^{44}\mathrm{Sc}$ با نیمه‌عمر "
                          f"{f(h_sc, '.2f', 'h')} و " r"$^{66}\mathrm{Ga}$ با نیمه‌عمر "
                          f"{f(h_ga, '.2f', 'h')}. " r"$t_{10}$ هر کدام چقدر است و در کدام رده تأمین می‌نشیند؟ کدام را "
                          r"می‌توان با پرواز فردا فرستاد؟",
                       r"$^{44}\mathrm{Sc}$: " f"{f(t_sc, '.1f', 'h')}، «منطقه‌ای»؛ " r"$^{66}\mathrm{Ga}$: "
                       f"{f(t_ga, '.1f', 'h')}، «ملی». پس از ۲۴ ساعت از اولی فقط {f(100 * 0.5 ** (24 / h_sc), '.1f')} "
                       f"درصد مانده است و از دومی {f(100 * 0.5 ** (24 / h_ga), '.0f')} درصد. فقط دومی را "
                       "می‌توان با پرواز فردا فرستاد."))
    # ---------------- level 2
    a4 = chain(300.0, 0.55, 35.0, 120.0, 30.0)
    ex.append(Exercise(2, r"یک روز بد: بازده عملی سنتز ۰٫۵۵ است، سنتز ۳۵ دقیقه و راه ۱۲۰ دقیقه طول "
                          r"می‌کشد، ولی بیمار فقط ۳۰ دقیقه پس از رسیدن محموله تزریق می‌شود و ۳۰۰ مگابکرل لازم "
                          r"دارد. بقیه زنجیره مثل ستون «برنامه» در @tbl-ch01-we3-walk است. در پایان بمباران چقدر لازم است؟",
                       f"{f(a4, '.0f', 'MBq')}. " r"مدت کل $5+35+40+15+120+30=245$ دقیقه است."))
    a5 = model.batch_need_geometric(12, 45.0, 25.0, 300.0, 0.0, TH, 0.93)
    ex.append(Exercise(2, r"دوازده بیمار هر ۲۵ دقیقه یکی تزریق می‌شوند و هر کدام ۳۰۰ مگابکرل می‌خواهند. نفر اول "
                          r"۴۵ دقیقه پس از پایان سنتز است و $\eta_\mathrm{post}=0.93$. فعالیت سری ساخت در پایان سنتز باید "
                          r"چقدر باشد؟",
                       f"{f(a5 / 1000, '.2f', 'GBq')}، " "با @eq-ch01-batch-geometric. جمع تزریق‌ها فقط "
                       f"{f(12 * 0.3, '.1f', 'GBq')} است."))
    ndc6 = model.to_non_decay_corrected(0.70, 40.0, TH)
    ndc6b = model.to_non_decay_corrected(0.70, 30.0, TH)
    ex.append(Exercise(2, r"بازده تصحیح‌شده یک سنتز چهل‌دقیقه‌ای برای $^{18}\mathrm{F}$ برابر ۷۰ درصد است. گروه "
                          r"سنتز همان شیمی را ده دقیقه سریع‌تر می‌کند. بازده عملی از چند به چند می‌رسد؟",
                       f"از {f(100 * ndc6, '.1f')} به {f(100 * ndc6b, '.1f')} درصد. بازده تصحیح‌شده همان ۷۰ می‌ماند، "
                       "چون شیمی عوض نشده است."))
    per_day3 = model.capacity_per_day(3, data.reg("pet.day_hours"), data.reg("pet.availability"),
                                      data.reg("pet.slot_min"))
    rate = 3 / (data.reg("pet.slot_min") / 60)           # injections per hour, busy period
    stay = data.reg("fdg.uptake_min") + sum(data.reg("pet60.room_times").values())
    rooms = model.little(rate, stay / 60)
    ex.append(Exercise(2, r"پردیس اسکنر سوم را خریده است و در ساعت‌های کار هر ۱۵ دقیقه یک بیمار تزریق می‌شود. هر بیمار "
                          f"اتاق را {f(stay, '.0f')} دقیقه نگه می‌دارد. شش اتاق جذبی که در درس ساختیم هنوز کافی است؟",
                       f"آهنگ ورود {f(rate, '.0f')} بیمار در ساعت است، پس میانگین {f(rooms, '.2f')} اتاق پر است. شش اتاق یعنی "
                       "تقریباً همیشه همه پرند و هر تأخیری در راهرو می‌ماند. قاعده سه اتاق برای هر اسکنر، نه اتاق "
                       "می‌دهد (@sec-ch01-i-little). فصل @sec-ch60 نشان می‌دهد که به جای این قاعده باید وقت خالی میان دو بیمار "
                       "هر اتاق را حساب کرد. در هر دو حساب، جای اتاق‌های بعدی را باید از روز اول در نقشه دید."))
    # ---------------- level 3
    P8 = 4.5e6
    n8 = sum(v for _, v in model.epi_scans(P8, inputs.indications()))
    sc8 = math.ceil(n8 / (per_day3 / 3 * data.reg("campus.work_days")))
    ex.append(Exercise(3, r"استان همسایه هم به پردیس می‌پیوندد و جمعیت حوزه به ۴٫۵ میلیون نفر می‌رسد. اگر نرخ‌ها همان "
                          r"بمانند، نیاز سالانه و تعداد اسکنر لازم چقدر است؟",
                       f"نیاز {f(n8, '.0f')} اسکن در سال است، یعنی دست‌کم {f(sc8, 'd')} اسکنر (گردشده به بالا). با "
                       "بهره‌وری ۸۵ درصد هم همین تعداد کافی است، ولی ظرفیت خالی زیادی نمی‌ماند."))
    _, rows, alloc, total, _, _, a_eob = we4_overfill.solve()
    c = data.reg("pet.cancellation_rate")
    per_c = alloc[-1] / rows[-1][3] / total * a_eob
    ex.append(Exercise(3, r"پنج درصد بیماران نمی‌آیند یا نوبتشان لغو می‌شود. اگر فعالیت آن‌ها به کس دیگری نرسد، در "
                          r"@exm-ch01-we4 برای هر بیمار **اسکن‌شده** بیمارستان ج چه فعالیتی در پایان بمباران لازم است؟",
                       f"{f(per_c, '.2f', 'GBq')} ÷ {f(1 - c, '.2f')} = "
                       f"{f(per_c / (1 - c), '.2f', 'GBq')}. فعالیتی که برای غایبان ساخته شده هم میان بیماران اسکن‌شده سرشکن می‌شود."))
    eq45 = model.equivalent_minutes(0.45, TH)
    eq60 = model.equivalent_minutes(0.60, TH)
    ex.append(Exercise(3, r"دو آزمایشگاه هر کدام باید یکی از این دو را بخرند: یک واحد درصد بازده بیشتر، یا سه دقیقه "
                          r"سنتز کوتاه‌تر با همان بازده تصحیح‌شده. بازده عملی اولی ۰٫۴۵ و دومی ۰٫۶۰ است. هر کدام "
                          r"چه بخرد؟",
                       f"یک واحد درصد برای اولی با {f(eq45, '.2f', 'min')} هم‌ارز است و برای دومی با {f(eq60, '.2f', 'min')} "
                       "(@eq-ch01-equiv). پس اولی بازده را بخرد و دومی زمان را."))
    # ---------------- level 4
    ex.append(Exercise(4, r"سه جمله از سه آدم خیرخواه: «سیکلوترون باید قوی باشد»؛ «بیمار نباید زیاد منتظر بماند»؛ «ویال‌ها "
                          r"همیشه به‌موقع برسند». هر کدام را به الزامی تبدیل کنید که بتوان آن را آزمود و رد کرد، و برای "
                          r"هر کدام روش راستی‌آزمایی، والد و منشأ عدد را بنویسید.",
                       "معیار: هر جمله یک «باید» دارد، یک عدد با یکا و زمان مرجع، و هیچ راه‌حلی را از پیش انتخاب "
                       "نمی‌کند. روش راستی‌آزمایی یکی از چهار روش تحلیل، بازرسی، نمایش و آزمون است و جمله به یک هدف از "
                       "@fig-ch01-req-tree وصل است. جمله دوم می‌گوید میانگین یا نفر آخر، و در چه برنامه‌ای "
                       "(@tbl-ch01-queue-day). «همیشه» جایش را به درصدی از روزها داده است، حتی اگر عددش هنوز "
                       "باز باشد (مانند [PR-08]{.ltr}).", design=True))
    ex.append(Exercise(4, r"برای الزام‌های [PR-03]{.ltr} و [PR-05]{.ltr} یک برنامه راستی‌آزمایی بنویسید که سه مرحله داشته باشد: "
                          r"روی کاغذ، در راه‌اندازی، و در بهره‌برداری. در هر مرحله چه داده‌ای جمع می‌کنید، چه کسی مسئول آن "
                          r"است، و چه نتیجه‌ای یعنی «رد شد»؟",
                       "معیار: روی کاغذ، تحلیل با برنامه‌های همین فصل. در راه‌اندازی، دست‌کم سه سری پیاپی و یک آزمون "
                       "حمل، با ثبت ساعت‌ها و فعالیت‌ها. در بهره‌برداری، شمردن ماهانه روزهایی که برنامه کامل تأمین "
                       "شد. مالک هر داده از @tbl-ch01-raci می‌آید."))
    # ---------------- level 5
    t_d, n_d = 240.0, 4
    fo_d = model.overfill_factor(t_d, TH)
    fo_c = model.overfill_factor(data.reg("hospitals.h_c")[1], TH)
    ex.append(Exercise(5, r"بیمارستان د، ۳۰۰ کیلومتر دورتر، با ۲۴۰ دقیقه راه و چهار بیمار در روز، می‌خواهد "
                          r"مشتری پردیس شود. ضریب فعالیت مازاد آن را با بیمارستان ج مقایسه کنید. بعد بنویسید با چه معیارهایی "
                          r"به آن‌ها جواب می‌دهید: بله، یا «از جای دیگری بخرید».",
                       f"ضریب د {f(fo_d, '.2f')} و ضریب ج {f(fo_c, '.2f')} است. معیارهای یک پاسخ کامل: فعالیت پایان "
                       "بمباران برای هر بیمار؛ حد چهار ساعت راه در راهنمای آژانس [@iaea_hhs11_2010]؛ اثر یک ساعت "
                       "ترافیک؛ هزینه هر تزریق؛ و گزینه‌های دیگر، مثل سیکلوترونی نزدیک‌تر یا ردیابی با نیمه‌عمر "
                       "بلندتر. فصل @sec-ch05 این‌ها را با عدد می‌سنجد.", design=True))
    n14, ties14, tot14 = best_split()
    ex.append(Exercise(5, r"در درس سری ساخت (@sec-ch01-g-batch) سری دوم از نفر نهم شروع شد. آیا این بهترین تقسیم "
                          r"بیماران میان دو سری است؟ تقسیمی را پیدا "
                          r"کنید که جمع فعالیت دو سری را کمینه می‌کند و بگویید اگر نوبت‌ها نامنظم باشند چه می‌شود.",
                       f"همه تقسیم‌های ممکن {f(n14, 'd')} بیمار به دو سری را امتحان کنید. کمترین جمع "
                       f"{f(tot14, '.3f', 'GBq')} است و وقتی به دست می‌آید که سری اول "
                       + " یا ".join(f(k, 'd') for k in ties14) +
                       " بیمار داشته باشد. وقتی فاصله‌ها برابرند، جمع فقط به اندازه دو گروه بستگی دارد، نه به ترتیب "
                       "آن‌ها. پس تقسیم درس از پیش بهترین بود. با نوبت‌های نامنظم، معمولاً بهتر است سری دوم پس از "
                       "یک فاصله بزرگ میان دو تزریق شروع شود.",
                       design=True))
    grow = {"mc_start_fraction", "mc_adoption_rate"}
    w_all, w_fix = mc_width({}), mc_width(grow)
    w2_all, w2_fix = mc_width({}, 1), mc_width(grow, 1)
    ex.append(Exercise(5, r"در @exm-ch01-we5 کسر آغاز $s_0$ و نرخ پذیرش $r$ را روی محتمل‌ترین مقدارشان ثابت کنید و پهنای نوار "
                          r"صدک ۱۰ تا ۹۰ را برای سال دوم و سال دهم دوباره حساب کنید. اگر فقط پول یک مطالعه را دارید، برای "
                          r"تصمیم ده‌ساله کدام ورودی را بهتر بشناسید؟",
                       f"سال دهم: پهنا از {f(w_all, '.0f')} به {f(w_fix, '.0f')} اسکن می‌رسد، تقریباً بی‌تغییر. سال دوم: "
                       f"از {f(w2_all, '.0f')} به {f(w2_fix, '.0f')}. پس سرعت پذیرش فقط برای سال‌های اول مهم است. برای "
                       "تصمیم ده‌ساله پول را خرج نرخ بروز، کسر نیازمند و تعداد اسکن کنید."))
    return ex


if __name__ == "__main__":
    write(1, "از نیاز بالینی [PET]{.ltr} تا الزامات تولید رادیونوکلئید",
          "پانزده تمرین، از گرم کردن تا تصمیم گرفتن. سطح‌های ۱ و ۲ را با کاغذ و ماشین‌حساب حل کنید. از سطح ۳ به بعد، "
          "برنامه‌های فصل کمکتان می‌کنند. تمرین‌های «طراحی باز» یک پاسخ درست ندارند؛ معیار یک پاسخ خوب در پیوست "
          "@sec-app-g آمده است، کنار پاسخ بقیه.",
          build(), [])
