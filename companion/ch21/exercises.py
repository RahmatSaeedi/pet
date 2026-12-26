"""Chapter 21 exercises and answers (D-006). Every number below is computed.

Inputs are benchmark values (tag b), NIST water data (tag b) or illustrative
values stated in the exercise text as «مقدار فرضی آموزشی». The «بررسی درک»
answers live in the chapter summary, so no self-check block is written.

    python companion/ch21/exercises.py
"""
from __future__ import annotations

import math

import common as c
import model
from common import R
from homayoun.exercises import Exercise, write


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    if unit and not unit.startswith("\\"):
        unit = r"\mathrm{" + unit + "}"
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


def ex_dh():
    ch = model.channel(2.0e-3, 66.5e-3, heated_width=63e-3)
    text = ("کانالی با فاصله دو صفحه $g=2.0\\ \\mathrm{mm}$ و عرض کانال $w=66.5\\ \\mathrm{mm}$ را در نظر "
            "بگیرید (مقدار فرضی آموزشی). (الف) قطر "
            "هیدرولیکی و قطر گرمادیده (مغز به عرض $63\\ \\mathrm{mm}$ زیر هر دو سطح) را حساب کنید. (ب) تقریب $D_h\\approx2g$ چند درصد خطا دارد؟")
    ans = ("(الف) $D_h=" + num(ch["Dh"] * 1e3, ".3f") + "\\ \\mathrm{mm}$، $D_{he}=" + num(ch["Dhe"] * 1e3, ".3f")
           + "\\ \\mathrm{mm}$. (ب) $2g=4.000\\ \\mathrm{mm}$؛ خطا " + mq((4.0 / (ch["Dh"] * 1e3) - 1) * 100, "+.2f") + " درصد.")
    return Exercise(1, text, ans)


def ex_film():
    T = 42.34
    k = c.props(T, "k")
    h = 18485 * 0.5 ** 0.8
    q = 229.3e3
    text = ("در نصف دبی اسمی، با فرض $h\\propto v^{0.8}$ و $h=18\\,485\\ \\mathrm{W/(m^2K)}$ در دبی اسمی، و همان شار گرمای میانگین "
            "$229.3\\ \\mathrm{kW/m^2}$ و همان دمای آب ($42.34$ درجه)، افت دمای لایه مرزی و ضخامت هم‌ارز را حساب کنید. (پایه این $h$: "
            "سرعت میانگین $551$ کانال، $3.400\\ \\mathrm{m/s}$، بی کنارگذر، درس @sec-ch21-b-newton؛ با سرعت کانال فصل @sec-ch20، "
            "$3.064\\ \\mathrm{m/s}$، $h$ کانال میانگین $17\\,011\\ \\mathrm{W/(m^2K)}$ است.)")
    ans = ("$h=" + num(h, ".0f") + "\\ \\mathrm{W/(m^2K)}$؛ افت دمای لایه مرزی " + mq(q / h, ".2f", "K") + "؛ $\\delta_\\mathrm{eq}=k/h="
           + num(k / h * 1e6, ".1f") + "\\ \\mu\\mathrm m$ (با $k=" + num(k, ".4f") + "$).")
    return Exercise(1, text, ans)


def ex_one_side():
    k = c.props(42.34, "k")
    g = 2.23e-3
    h2 = model.NU_LAM_UHF_2SIDES * k / (2 * g)
    h1 = model.NU_LAM_UHF_1SIDE * k / (2 * g)
    text = ("جریان آرام توسعه‌یافته میان دو صفحه با فاصله $g=2.23\\ \\mathrm{mm}$: یک بار با شار برابر روی دو دیواره ($\\mathrm{Nu}=140/17$) و "
            "یک بار با یک دیواره گرم و دیگری عایق ($\\mathrm{Nu}=70/13$)، هر دو بر پایه $2g$. $h$ هر دو را با $k$ آب در $42.34$ درجه حساب کنید. چرا گرمایش "
            "یک‌سویه بدتر است؟ روش گام‌های درس @sec-ch21-c-laminar را برای حالت یک‌سویه بنویسید (شرط $dT/ds=0$ روی دیواره عایق).")
    steps = "\n".join([
        "",
        "",
        r"$$",
        r"\begin{aligned}",
        r"\frac{d^2T}{ds^2}&=\frac{6\,q''g}{k}\,(s-s^2),\\",
        r"\Bigl(\frac{dT}{ds}\Bigr)_{s=1}=0\ &\Rightarrow\ C_1=-\frac{q''g}{k},\\",
        r"T-T_w&=\frac{q''g}{k}\Bigl(s^3-\frac{s^4}{2}-s\Bigr),\\",
        r"\int_0^1 6s(1-s)\Bigl(s^3-\frac{s^4}{2}-s\Bigr)ds&=6\Bigl(\frac15-\frac14+\frac1{14}-\frac13+\frac14\Bigr)\\",
        r"&=6\times\Bigl(-\frac{13}{210}\Bigr)=-\frac{13}{35},\\",
        r"T_b-T_w&=-\frac{13}{35}\,\frac{q''g}{k},\\",
        r"h=\frac{q''}{T_w-T_b}&=\frac{35\,k}{13\,g},\\",
        r"\mathrm{Nu}=\frac{h\,(2g)}{k}&=\frac{70}{13}=5.385 .",
        r"\end{aligned}",
        r"$$",
        "",
        "",
    ])
    ans = ("دوسویه " + mq(h2, ".0f", "W/(m^2K)") + "، یک‌سویه " + mq(h1, ".0f", "W/(m^2K)") + " (نسبت "
           + mq(h1 / h2, ".3f") + "). گام‌های اشتقاق، مانند درس @sec-ch21-c-laminar، با دیواره گرم در $s=0$ و دیواره عایق در $s=1$: "
           "(۱) نیمرخ سرعت همان پوازی است، $u/u_m=6s(1-s)$ (@eq-ch21-poiseuille)، چون شرط گرمایی در معادله تکانه نیست. "
           "(۲) ترازنامه انرژی کل، این بار با **یک** دیواره گرم: $\\varrho c_pu_mg\\,dT_b/dx=q''$؛ با همان استدلال ترازنامه یک لایه، "
           "$k\\,\\partial^2T/\\partial y^2=(q''/g)(u/u_m)$. (۳) دو انتگرال‌گیری: شرط تقارن درس جای خود را به $dT/ds=0$ روی دیواره عایق "
           "می‌دهد، و شرط شار روی دیواره گرم خودبه‌خود برقرار می‌شود ($-(k/g)C_1=q''$). (۴) دمای توده با وزن سرعت. (۵) $h$ و عدد ناسلت:"
           + steps
           + "یعنی $\\mathrm{Nu}=70/13\\approx5.385$ بر پایه $2g$، در برابر $140/17=8.235$ دوسویه؛ نسبت $h$ها همان $(70/13)/(140/17)=17/26="
           + num(17 / 26, ".3f") + "$ است. "
           "در حالت یک‌سویه گرما باید تا دیواره دیگر هم برسد و آب کنار دیواره عایق، که تندترین جریان را ندارد، کمتر به کار "
           "می‌آید؛ دمای توده به دمای دیواره گرم دورتر است.")
    return Exercise(2, text, ans)


def ex_analogy():
    re, pr = 1.5e4, 3.0
    db = model.nu_dittus_boelter(re, pr)
    co = model.nu_colburn_analogy(re, pr, model.f_mcadams(re))
    gn = model.nu_gnielinski(re, pr)
    text = ("برای $\\mathrm{Re}=15\\,000$ و $\\mathrm{Pr}=3$، عدد ناسلت را با دیتوس–بولتر، قیاس کولبرن با $f=0.184\\,\\mathrm{Re}^{-0.2}$ و "
            "گنیلینسکی حساب کنید. اختلاف دیتوس–بولتر و کولبرن را به نمای پرانتل نسبت دهید.")
    ans = ("دیتوس–بولتر " + mq(db, ".1f") + "، کولبرن " + mq(co, ".1f") + "، گنیلینسکی " + mq(gn, ".1f") + ". نسبت دیتوس–بولتر به کولبرن "
           + mq(db / co, ".4f") + " دقیقاً $3^{0.4}/3^{1/3}=" + num(3 ** 0.4 / 3 ** (1 / 3), ".4f") + "$ است.")
    return Exercise(2, text, ans)


def ex_zmax():
    s = c.reference()
    p = c.hot_channel(s)
    mid = len(p["z"]) // 2
    dT_f = p["Tw"][mid] - p["Tb"][mid]
    H = s["geom"]["H"]
    out = []
    for he in (0.63, 0.76):
        z = model.zmax_wall(H, he, p["dT_rise"], dT_f)
        out.append((he, z))
    text = ("با گرم شدن کانال داغ $" + num(p["dT_rise"], ".2f") + "$ کلوین و افت دمای لایه مرزی در میانه $" + num(dT_f, ".2f")
            + "$ کلوین (هر دو از درس @sec-ch21-d-profile)، جای بیشینه دمای دیواره را با @eq-ch21-zmax برای $H_e=0.63$ و $0.76\\ \\mathrm m$ "
            "حساب کنید (فرض: افت دمای لایه مرزی در میانه در هر دو یکی است). کدام بیشینه را پایین‌تر می‌برد و چرا؟")
    ans = ("$H_e=0.63$: " + mq(out[0][1] * 100, ".1f", "cm") + "؛ $H_e=0.76$: " + mq(out[1][1] * 100, ".1f", "cm")
           + ". کسینوس پهن‌تر ($H_e=0.76$) پس از میانه کندتر پایین می‌آید، پس افت دمای لایه مرزی دیرتر کم می‌شود و بیشینه دمای دیواره"
           " دورتر از میانه، پایین‌دست‌تر در کانال، است.")
    return Exercise(2, text, ans)


def ex_nucleus():
    sat = c.sat()
    Tk = sat["T"] + 273.15
    dT3 = model.nucleus_superheat(3e-6, sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
    q = 400e3
    r = model.tangency_radius(q, sat["k_l"], sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
    dT = model.davis_anderson_dT(q, sat["k_l"], sat["sigma"], Tk, sat["rho_v"], sat["h_fg"])
    text = ("در $1.7$ بار: (الف) فراگرمایش لازم برای حبابی به شعاع $3\\ \\mu\\mathrm m$ را با @eq-ch21-nucleus حساب کنید. (ب) در شار "
            "$400\\ \\mathrm{kW/m^2}$، شعاع نخستین حباب و فراگرمایش دیواره در آغاز جوشش را با رابطه مماس حساب کنید و با برگلس–روزنو بسنجید.")
    ans = ("(الف) " + mq(dT3, ".2f", "K") + ". (ب) $r^*=" + num(r * 1e6, ".2f") + "\\ \\mu\\mathrm m$، $\\Delta T_w=" + num(dT, ".2f")
           + "\\ \\mathrm K$؛ برگلس–روزنو " + mq(model.bergles_rohsenow_dT(q, 1.7), ".2f", "K") + ".")
    return Exercise(2, text, ans)


def ex_br_pressure():
    q = 800e3
    vals = [(p, model.bergles_rohsenow_dT(q, p), c.t_sat(p)) for p in (1.5, 1.7, 2.0)]
    text = ("با @eq-ch21-br-inverse، فراگرمایش دیواره در آغاز جوشش را در شار $800\\ \\mathrm{kW/m^2}$ برای فشارهای $1.5$، $1.7$ و $2.0$ بار "
            "حساب کنید و دمای دیواره در آغاز جوشش ($T_\\mathrm{sat}+\\Delta T_\\mathrm{ONB}$) را بدهید. کدام اثر فشار بزرگ‌تر است: بر "
            "$T_\\mathrm{sat}$ یا بر فراگرمایش؟")
    ans = ("؛ ".join("$p=" + num(p, ".1f") + "$: $\\Delta T=" + num(d, ".2f") + "$، $T_\\mathrm{ONB}=" + num(t + d, ".2f") + "$"
                    for p, d, t in vals)
           + ". اثر فشار بر $T_\\mathrm{sat}$ (حدود $18$ تا $20$ درجه بر بار) بسیار بزرگ‌تر از اثر آن بر فراگرمایش است.")
    return Exercise(3, text, ans)


def ex_wf():
    s, r = c.reference(), None
    g = s["geom"]
    p = c.hot_channel(s)
    ts = c.t_sat(c.ch20()["p_out"])
    gap = 1.8e-3
    ch = model.channel(gap, g["width"], heated_width=g["meat_width"])
    R1 = model.whittle_forgan_R(ch["Dhe"], g["H"], 32.5)
    R0 = model.whittle_forgan_R(g["Dhe"], g["H"], 32.5)
    text = ("اگر فاصله دو صفحه $g=1.8\\ \\mathrm{mm}$ بود (مقدار فرضی آموزشی؛ عرض کانال $w$ همان $66.5\\ \\mathrm{mm}$) و گرم شدن کانال داغ همان $"
            + num(p["dT_rise"], ".2f")
            + "$ درجه می‌ماند، $R$ ویتل–فورگان ($\\eta=32.5$) و نسبت توان آغاز ناپایداری جریان $F_{P,\\mathrm{OFI}}$ را با $T_\\mathrm{sat,out}="
            + num(ts, ".2f")
            + "$ حساب کنید و با فاصله $2.23\\ \\mathrm{mm}$ بسنجید. چرا فرض «همان گرم شدن» در واقع برقرار نیست؟")
    ans = ("$D_{he}=" + num(ch["Dhe"] * 1e3, ".3f") + "\\ \\mathrm{mm}$، $R=" + num(R1, ".4f") + "$، نسبت "
           + mq(R1 * (ts - s["T_in"]) / p["dT_rise"], ".3f") + " (در برابر $R=" + num(R0, ".4f") + "$ و "
           + mq(R0 * (ts - s["T_in"]) / p["dT_rise"], ".3f") + "). کانال باریک‌تر با همان افت فشار دبی کمتری می‌گیرد (@eq-ch21-gap)، پس "
           "گرم شدن بیشتر و نسبت از این هم کمتر است.")
    return Exercise(3, text, ans)


def ex_mirshak():
    q = model.chf_mirshak(2.0, 40.0, 1.7)
    text = ("شار گرمای بحرانی میرشاک را برای سرعت $2.0\\ \\mathrm{m/s}$، زیراشباعی خروجی $40$ کلوین و فشار $1.7$ بار حساب کنید (مقدار فرضی "
            "آموزشی). اگر بیشینه شار گرما $0.58\\ \\mathrm{MW/m^2}$ باشد، نسبت شار گرمای بحرانی چقدر است؟ آیا این شرایط درون بازه داده‌های رابطه است؟")
    ans = ("$q''_\\mathrm{CHF}=" + num(q / 1e6, ".3f") + "\\ \\mathrm{MW/m^2}$، نسبت " + mq(q / 0.58e6, ".2f")
           + ". سرعت ($1.52$ تا $13.72$)، فشار ($1.7$ تا $5.8$) و زیراشباعی ($5$ تا $75$) همه درون بازه‌اند.")
    return Exercise(3, text, ans)


def ex_sudo():
    s = c.reference(flow_frac=1.0 / 3.064)
    rr = c.ratios(s, s["F_E"], s["F_E"], s["F_E"])
    sk = rr["sk"]
    text = ("کانال داغ با ضریب‌های محک، با سرعت $1.0\\ \\mathrm{m/s}$ (تقریباً یک‌سوم سرعت اسمی) و توان $10\\ \\mathrm{MW}$: $G^*$، رژیم طرح سودو–کامیناگا، "
            "$q^*$ و شار گرمای بحرانی را بیابید و نسبت آن به بیشینه شار گرما را بدهید (برنامه همراه، تابع `ratios`؛ همان قرار [PLTEMP]{.ltr} درس @sec-ch21-g-sudo).")
    ans = ("$G^*=" + num(sk["Gstar"], ".1f") + "$، $G^*_1=" + num(sk["G1"], ".0f") + "$، رژیم دبی متوسط رو به پایین؛ $q^*_2="
           + num(sk["q2"], ".4f") + "$، $q^*_3=" + num(sk["q3"], ".5f") + "$؛ $q''_\\mathrm{CHF}=" + num(sk["q_chf"] / 1e6, ".3f")
           + "\\ \\mathrm{MW/m^2}$، نسبت " + mq(rr["chfr_sk"], ".3f") + ".")
    return Exercise(3, text, ans)


def ex_gap():
    g = model.gap_subfactors(1.0, 0.95, 0.25)
    gl = (1 / 0.95) ** 3
    text = ("فاصله دو صفحه یک کانال $5$ درصد کمتر از اسمی است. زیرضریب‌های $F_\\mathrm{bulk}$ و $F_h$ را با @eq-ch21-gap برای $\\alpha=0.25$ حساب کنید "
            "و $F_\\mathrm{bulk}$ را با حالت جریان آرام مقایسه کنید.")
    ans = ("آشفته: $F_\\mathrm{bulk}=" + num(g["F_bulk"], ".4f") + "$، $F_h=" + num(g["F_h"], ".4f") + "$، نسبت سرعت $"
           + num(g["v_ratio"], ".4f") + "$؛ آرام: $F_\\mathrm{bulk}=" + num(gl, ".4f") + "$.")
    return Exercise(3, text, ans)


def ex_combine():
    ran = [1.10, 1.08, 1.05, 1.03]
    sysf = [1.05]
    text = ("زیرضریب‌های تصادفی $1.10$، $1.08$، $1.05$، $1.03$ و یک زیرضریب سیستماتیک $1.05$ (مقدار فرضی آموزشی): ضریب قطعی، آماری (همه "
            "با جمع مربع‌ها) و آمیخته را حساب کنید. کدام را برای «با احتمال معین» به کار می‌برید و چرا؟")
    ans = ("قطعی " + mq(model.combine_deterministic(ran + sysf), ".4f") + "، آماری " + mq(model.combine_statistical(ran + sysf), ".4f")
           + "، آمیخته " + mq(model.combine_mixed(sysf, ran), ".4f") + ". آمیخته: زیرضریب سیستماتیک همه کانال‌ها را با هم تغییر می‌دهد و "
           "نباید در جمع مربع‌ها وارد شود. روش آمیخته روش مرجع کتاب است؛ هم‌خوانی آن با مونت‌کارلو (مثال @exm-ch21-mc) "
           "شاهدی بر فرض‌هایش نیست، چون هر دو بر همان فرض‌ها بنا شده‌اند.")
    return Exercise(4, text, ans)


def ex_inlet():
    s0 = c.reference()
    r0 = c.ratios(s0, 1.2, 1.2, 1.2)
    s1 = dict(s0, T_in=45.0)
    r1 = c.ratios(s1, 1.2, 1.2, 1.2)
    lin = r0["ofi"] - r0["R_wf"] / (r0["T_out"] - s0["T_in"]) * 7.0
    text = ("دمای ورودی $45$ درجه (مقدار فرضی آموزشی، نه یک حالت کاری): نسبت توان آغاز ناپایداری جریان را یک بار با مشتق @eq-ch21-sens-ofi (خطی، از "
            "$38$ درجه) و یک بار با حل دوباره مدل بیابید. نسبت توان آغاز جوشش هسته‌ای در $45$ درجه چقدر است؟")
    ans = ("خطی " + mq(lin, ".3f") + "، حل دوباره " + mq(r1["ofi"], ".3f") + "؛ نسبت توان آغاز جوشش هسته‌ای " + mq(r1["onb"], ".3f")
           + " (در برابر " + mq(r0["onb"], ".3f") + " در $38$ درجه).")
    return Exercise(4, text, ans)


def ex_design_flow():
    s0 = c.reference()
    rows = []
    for fr in (0.9, 1.1):
        r = c.ratios(dict(s0, flow_frac=fr), 1.2, 1.2, 1.2)
        rows.append((fr, r))
    text = ("(طراحی باز) دو گزینه آموزشی دبی قلب، $900$ و $1100\\ \\mathrm{m^3/h}$، را مقایسه کنید: نسبت توان آغاز جوشش هسته‌ای، نسبت توان آغاز ناپایداری جریان و نسبت شار گرمای بحرانی "
            "(با فرض این‌که سرعت کانال با دبی متناسب است و نیمرخ فشار فصل @sec-ch20 عوض نمی‌شود)، و آنچه بیرون از این فصل باید سنجیده شود "
            "(افت فشار و توان پمپ، سرعت بحرانی صفحه‌ها در فصل @sec-ch20). معیار پذیرش ننویسید.")
    ans = ("؛ ".join(mq(fr * 1000, ".0f", r"\mathrm{m^3/h}") + ": آغاز جوشش " + mq(r["onb"], ".3f") + "، ناپایداری "
                    + mq(r["ofi"], ".3f") + "، شار گرمای بحرانی (میرشاک) " + mq(r["chfr_m"], ".2f") for fr, r in rows)
           + ". معیار پاسخ کامل: افت فشار تقریباً با نمای $1.75$ دبی و توان پمپ با نمای $2.75$ بالا می‌رود؛ سرعت کانال باید با سرعت بحرانی "
           "میلر سنجیده شود؛ فشار کانال و دمای اشباع هم با دبی تغییر می‌کنند؛ هیچ عددی معیار پذیرش نیست و انتخاب با مبنای ایمنی است.")
    return Exercise(5, text, ans, design=True)


def ex_design_hcf():
    text = ("(طراحی باز) یک «برنامه مطالعه ضریب‌های کانال داغ» برای سوخت قلب همایون بنویسید: کدام رواداری‌ها و عدم قطعیت‌ها، از کدام داده "
            "(مشخصات ساخت، آمار بازرسی، عدم قطعیت مدل نوترونی، داده‌های آزمایشی رابطه‌ها)، هر کدام روی کدام ضریب ($F_q$، $F_\\mathrm{bulk}$، "
            "$F_\\mathrm{film}$)، کدام تصادفی و کدام سیستماتیک، و با کدام سطح اطمینان. بگویید چه کسی روش ترکیب و عدد پذیرش را تعیین می‌کند.")
    ans = ("معیار پاسخ کامل: (۱) فهرست زیرضریب‌ها با ساختار درس @sec-ch21-h-subfactors و جای هر کدام (@eq-ch21-hcf)؛ (۲) منبع هر عدد و "
           "معنای آماری آن (کران مطلق یا $k_\\sigma$ انحراف معیار)؛ (۳) جدا کردن سیستماتیک و تصادفی و روش آمیخته (@eq-ch21-mixed)، با "
           "مونت‌کارلو (مثال @exm-ch21-mc) در کنار آن، و با این یادآوری که هم‌خوانی آن دو شاهدی بر فرض‌هایشان نیست؛ (۴) هم‌بستگی‌های ممکن (ضخامت مغز و اورانیم صفحه)؛ (۵) پرسش آماری «کانال داغ در میان همه"
           " کانال‌ها» (فصل @sec-ch17)؛ (۶) روش و عدد پذیرش در مبنای ایمنی مجوزدار تعیین و توسط نهاد قانونی تأیید می‌شوند، بیرون از دامنه "
           "این کتاب.")
    return Exercise(5, text, ans, design=True)


def main():
    exercises = [ex_dh(), ex_film(), ex_one_side(), ex_analogy(), ex_zmax(), ex_nucleus(),
                 ex_br_pressure(), ex_wf(), ex_mirshak(), ex_sudo(), ex_gap(), ex_combine(),
                 ex_inlet(), ex_design_flow(), ex_design_hcf()]
    intro = ("تمرین‌ها از سطح مبانی تا طراحی باز چیده شده‌اند. عددهای داده از مسئله محک (پیوست @sec-app-d)، از جدول‌های [NIST]{.ltr} یا "
             "مقدارهای فرضی آموزشی‌اند که در متن تمرین گفته شده‌اند. هیچ عددی حد کاری یا معیار پذیرش نیست. پاسخ‌ها در پیوست @sec-app-g "
             "آمده‌اند و همه نتیجه آموزشی‌اند — مقدار طراحی نیستند.")
    write(21, "انتقال گرمای جابه‌جایی و تحلیل کانال داغ", intro, exercises, [])


if __name__ == "__main__":
    main()
