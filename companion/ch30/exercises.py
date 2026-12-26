"""Chapter 30 exercises and answers (D-006). Every number below is computed.

Inputs are evaluated data and register values through common, the chapter's
model functions, or illustrative values stated in the exercise text as
«مقدار فرضی آموزشی». The «بررسی درک» answers live in the lesson answer files,
so no self-check block is written here.

    python companion/ch30/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

import calib as k
import common as c
import lib_c
import model
from homayoun.exercises import Exercise, write


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


def pct(x, spec=".2f"):
    return "$" + num(x, spec) + r"\ \%$"


def ex_decay():
    lam = c.lam_s("F-18")
    r, dt = 180.0, 12.0
    f = math.exp(lam * dt * 60.0)
    text = (r"دزکالیبراتور برای یک نمونه $^{18}\mathrm{F}$ فعالیت $180\ \mathrm{MBq}$ را نشان می‌دهد، $12$ دقیقه پس از زمان مرجع. "
            "فعالیت در زمان مرجع و اثر یک دقیقه خطای ساعت را بدهید (درس @sec-ch30-b-model).")
    ans = (r"$e^{\lambda\Delta t}=" + num(f, ".4f") + "$ و $A=" + num(r * f, ".1f") + r"\ \mathrm{MBq}$؛ "
           "یک دقیقه خطای ساعت " + pct(lam * 60 * 100) + " نسبی است، یعنی $"
           + num(r * f * lam * 60, ".2f") + r"\ \mathrm{MBq}$.")
    return Exercise(1, text, ans)


def ex_share():
    rho = float(model.ratio_from_share(0.05))
    f = float(model.share_from_ratio(0.3))
    text = ("(الف) سهم ناخالصی از کل فعالیت $0.05$ است؛ نسبت $A_i/A_p$ چند است؟ (ب) نسبت $0.3$ است؛ سهم از کل چند است؟ "
            "(پ) در هر دو حالت اختلاف دو تعریف را با پایه‌اش بگویید.")
    ans = (r"(الف) $\rho=f_i/(1-f_i)=" + num(rho, ".4f") + r"$. (ب) $f_i=\rho/(1+\rho)=" + num(f, ".4f")
           + r"$. (پ) (الف) $\rho$ از $f_i$ " + pct((rho / 0.05 - 1) * 100, ".1f")
           + r" بزرگ‌تر است (پایه $f_i$)؛ (ب) $f_i$ از $\rho$ " + pct((1 - f / 0.3) * 100, ".1f")
           + r" کوچک‌تر است (پایه $\rho$).")
    return Exercise(1, text, ans)


def ex_roi():
    g, b1, b2, n, m = 2500.0, 400.0, 380.0, 12, 10
    net, u = model.roi_net(g, b1, b2, n, m)
    text = ("ناحیه قله $n=12$ کانال و هر پنجره کناری $m=10$ کانال دارد؛ شمارش کل $2500$ و شمارش پنجره‌های کناری $400$ و $380$ است. "
            "شمارش خالص قله و عدم قطعیت استانداردش چیست؟ (@eq-ch30-roi)")
    ans = (r"$N=N_\mathrm g-\frac{n}{2m}(B_1+B_2)=" + num(net, ".1f") + r"$ و $u=\sqrt{N_\mathrm g+(n/2m)^2(B_1+B_2)}=" + num(u, ".1f")
           + "$ شمارش (" + pct(100 * u / net) + " نسبی).")
    return Exercise(2, text, ans)


def ex_fwhm():
    f1 = k.fwhm_hpge(1332.492)
    text = (r"پهنای کامل در نیمه بیشینه قله $1332.5\ \mathrm{keV}$ ($^{60}\mathrm{Co}$) را برای [HPGe]{.ltr} آموزشی فصل "
            r"(درس @sec-ch30-d-resolution) و پهنای نسبی آن را حساب کنید؛ و برای $\mathrm{NaI}$ با $7\ \%$ در $662\ \mathrm{keV}$ (مقدار فرضی آموزشی؛ [داده نیازمند تأیید]).")
    ans = (r"$\mathrm{FWHM}=" + num(f1, ".3f") + r"\ \mathrm{keV}$، یعنی " + pct(100 * f1 / 1332.492, ".3f")
           + r" (پایه خود انرژی)؛ برای $\mathrm{NaI}$ برابر "
           + mq(model.nai_fwhm(1332.492, 0.07), ".1f", r"\mathrm{keV}") + ".")
    return Exercise(2, text, ans)


def ex_activity():
    fit = k.fit_efficiency(k.calibration_record())
    eps, ue = k.eps_fit(fit, 661.657)
    i, t, n = 0.851, 1800.0, 250000.0
    a = n / (eps * i * t)
    text = (r"در قله $661.657\ \mathrm{keV}$ ($I_\gamma=0.851$) در زمان زنده $1800\ \mathrm s$، $2.5\times10^{5}$ شمارش خالص دیده شده است. "
            "با منحنی بازده برازش‌شده فصل، فعالیت و سهم عدم قطعیت بازده و شمارش را بدهید.")
    ans = (r"$\varepsilon=" + num(eps, ".5f") + "$ با عدم قطعیت " + pct(100 * ue) + r" نسبی (پایه: $\varepsilon$)؛ $A=N/(\varepsilon I t)="
           + num(a, ".3e") + r"\ \mathrm{Bq}$ با سهم بازده " + pct(100 * ue) + " نسبی و سهم شمارش "
           + pct(100 / math.sqrt(n)) + ".")
    return Exercise(2, text, ans)


def ex_budget():
    rel = [0.004, 0.012, 0.008, 0.005]
    uc, cont = model.gum_combine([1, 1, 1, 1], rel)
    sh = model.variance_shares(cont)
    text = ("چهار ورودی مستقل با عدم قطعیت نسبی $0.4$، $1.2$، $0.8$ و $0.5$ درصد در یک مدل حاصل‌ضربی داریم. "
            "$u_c$ و $U$ ($k=2$) و سهم هر ورودی از واریانس را بدهید.")
    ans = ("$u_c=" + num(100 * uc, ".3f") + r"\ \%$ و $U=" + num(200 * uc, ".2f") + r"\ \%$؛ سهم‌ها: "
           + "، ".join(pct(100 * s_, ".1f") for s_ in sh) + ".")
    return Exercise(3, text, ans)


def ex_ad():
    s0, lc, ld = model.currie(100.0, 0.5)
    a = model.activity_limit(ld, 0.0089, 0.294, 3600.0)
    text = (r"خط $378.5\ \mathrm{keV}$ ($I_\gamma=0.294$، $\varepsilon=0.0089$) در $3600\ \mathrm s$ شمرده می‌شود؛ زمینه $B=100$ شمارش است و از پنجره‌های کناری برآورد می‌شود ($\varrho=0.5$). "
            r"$L_D$ و $A_D$ را بدهید و بگویید اگر فعالیت محصول در نمونه شمارش‌شده $1\ \mathrm{MBq}$ باشد، نسبت **فعالیت‌ها** چند است.")
    ans = ("$L_D=" + num(ld, ".2f") + "$ شمارش، $A_D=" + num(a, ".3f") + r"\ \mathrm{Bq}$؛ نسبت $" + num(a / 1e6, ".2e")
           + "$ (فعالیت ناخالصی به فعالیت محصول در نمونه شمارش‌شده).")
    return Exercise(3, text, ans)


def ex_en():
    a1, u1, a2, u2 = 297.27, 5.16, 292.0, 3.65   # 1.736 % and 1.25 % of the values
    e0 = model.compare_en(a1, u1, a2, u2, 0.0)
    e5 = model.compare_en(a1, u1, a2, u2, 0.5)
    e9 = model.compare_en(a1, u1, a2, u2, 0.9)
    text = (r"دو روش $297.27\pm5.16$ و $292.0\pm3.65\ \mathrm{MBq}$ ($k=1$) داده‌اند. اختلاف بهنجار $z$ (@eq-ch30-h-report-z) را برای همبستگی $0$، $0.5$ و $0.9$ حساب کنید و بگویید "
            "همبستگی مثبت $z$ را بزرگ‌تر می‌کند یا کوچک‌تر، و چرا.")
    ans = ("$z=" + num(e0, ".2f") + "$، $" + num(e5, ".2f") + "$ و $" + num(e9, ".2f")
           + "$؛ بزرگ‌تر. خطای مشترک در تفاضل حذف می‌شود، پس مخرج $z$ کوچک‌تر می‌شود، ولی صورت همان است. "
           "با همبستگی $0.9$، $z$ از دو هم می‌گذرد. همبستگی را باید از ورودی‌های مشترک واقعی (چشمه مرجع، زمان) تعیین کرد.")
    return Exercise(4, text, ans)


def ex_currie():
    b, ratio = 100.0, 1.0
    s0, lc, ld = model.currie(b, ratio)
    text = ("زمینه مورد انتظار در پنجره یک قله $B=100$ شمارش است و شاهد با زمان برابر ($\\varrho=1$) "
            "شمرده می‌شود. با $k_\\alpha=k_\\beta=1.645$ مقدار $\\sigma_0$، $L_C$ و $L_D$ را بدهید "
            "(@eq-ch30-lc و @eq-ch30-ld).")
    ans = ("$\\sigma_0=\\sqrt{B(1+\\varrho)}=" + num(s0, ".2f") + "$؛ $L_C=" + num(lc, ".2f")
           + "$ و $L_D=k^2+2L_C=" + num(ld, ".2f") + "$ شمارش.")
    return Exercise(1, text, ans)






def ex_concept():
    text = ("**پرسش مفهومی.** درست یا نادرست؟ هر کدام را در دو جمله توضیح دهید: (الف) «دزکالیبراتور تنظیم‌شده برای "
            "$^{99m}\\mathrm{Tc}$ اگر ظرف و جای نمونه یکی باشد، فعالیت $^{18}\\mathrm F$ را درست نشان می‌دهد.» (ب) «اگر قله دیده نشد "
            "فعالیت صفر است.» (پ) «افزایش تعداد خوانش‌های دزکالیبراتور عدم قطعیت $U$ را به‌طور محسوس کم می‌کند.» "
            "(ت) «$\\chi^2/\\nu\\approx1$ ثابت می‌کند نمونه تک‌نوکلئیدی است.»")
    ans = ("(الف) نادرست؛ جریان به نوکلئید بستگی دارد و $R=A\\,K_x/K_s$ (درس @sec-ch30-c-response). (ب) نادرست؛ نتیجه زیر "
           "$L_C$ یعنی «آشکار نشد». این نه ثابت می‌کند فعالیت صفر است و نه می‌گوید با چه احتمالی از $L_D$ کمتر است. "
           "$1-\\beta$ احتمال آشکار شدن فعالیتی برابر حد آشکارسازی است، پیش از اندازه‌گیری (درس @sec-ch30-e-blank). "
           "(پ) نادرست؛ بودجه (مثال @exm-ch30-we3) را ورودی‌های سیستماتیک می‌سازند: زیرجمع سیستماتیک $99.1\\ \\%$ از واریانس $u_c^2$ است (پایه: $u_c^2$ بودجه کامل مثال، و $98.2\\ \\%$ برای چهار ورودی غالب همان مثال)، نه تکرارپذیری. "
           "(ت) نادرست؛ ناخالصی کوچک، وقتی نقطه‌ها کم‌اند، در باقی‌مانده‌ها الگو نمی‌سازد، پس آزمون آن را آشکار نمی‌کند (درس @sec-ch30-f-residual).")
    return Exercise(1, text, ans)


def ex_misread():
    kx, ks = lib_c.k_resp("F-18"), lib_c.k_resp("Tc-99m")
    r = 300.0
    text = ("محفظه آموزشی این فصل (درس @sec-ch30-c-response) برای $^{99m}\\mathrm{Tc}$ تنظیم شده و عدد $300\\ \\mathrm{MBq}$ را "
            "برای یک نمونه $^{18}\\mathrm F$ نشان می‌دهد. با پاسخ‌های برنامه، فعالیت واقعی و نسبت خوانش به فعالیت واقعی را بدهید.")
    ans = ("$K_\\mathrm{F}=" + num(kx, ".4f") + "$ و $K_\\mathrm{Tc}=" + num(ks, ".4f") + "\\ \\mathrm{pA/MBq}$؛ $R/A=K_x/K_s="
           + num(kx / ks, ".3f") + "$؛ پس $A=R\\,K_s/K_x=" + num(r * ks / kx, ".1f") + "\\ \\mathrm{MBq}$ (خوانش "
           + num(kx / ks, ".2f") + " برابر فعالیت است).")
    return Exercise(2, text, ans)








def ex_halflife():
    t = np.array([0.0, 20.0, 40.0, 60.0])
    n = np.array([8000.0, 6550.0, 5320.0, 4370.0])
    lam, c0, cov, chi2, dof, res = model.wls_exp(t, n)
    th, uth = model.half_life_from_lambda(lam, math.sqrt(cov[1, 1]))
    text = ("چهار شمارش $8000$، $6550$، $5320$ و $4370$ در $t=0,20,40,60\\ \\mathrm{min}$ داده شده (مقدار فرضی آموزشی). "
            "با برازش وزن‌دار $\\ln N$ نیمه‌عمر، عدم قطعیت و $\\chi^2$ را بدهید.")
    ans = ("$\\lambda=" + num(lam, ".6f") + "\\ \\mathrm{min^{-1}}$، $T_{1/2}=" + num(th, ".1f") + "\\pm" + num(uth, ".1f")
           + "\\ \\mathrm{min}$، $\\chi^2=" + num(chi2, ".2f") + "$ با " + str(dof) + " درجه آزادی.")
    return Exercise(3, text, ans)


def ex_growth():
    lp = math.log(2) / c.data.half_life("Lu-177", "d")
    li = math.log(2) / c.data.half_life("Lu-177m", "d")
    x0 = float(c.data.reg("chains04.lu177m_ratio_eob"))
    t = math.log(model.ratio_from_share(5e-4) / x0) / (lp - li)
    text = ("با نسبت آغازین $2\\times10^{-4}$ ($^{177m}\\mathrm{Lu}$ به $^{177}\\mathrm{Lu}$)، پس از چند روز سهم ناخالصی از کل فعالیت "
            "به $5\\times10^{-4}$ می‌رسد؟ (سطح آموزشی؛ رشد دختر را نادیده بگیرید.) نسبت در $21$ روز چند است؟")
    ans = ("$t=\\ln(\\rho^\\ast/\\rho(0))/(\\lambda_p-\\lambda_i)=" + num(t, ".2f") + "\\ \\mathrm d$ با $\\rho^\\ast=" + num(float(model.ratio_from_share(5e-4)), ".4e")
           + "$؛ در $21\\ \\mathrm d$ نسبت $" + num(x0 * math.exp((lp - li) * 21), ".3e") + "$.")
    return Exercise(3, text, ans)








def ex_sum():
    text = ("با توجه به درس @sec-ch30-d-summing: در هندسه نزدیک، چرا $^{60}\\mathrm{Co}$ با دو خط پیاپی $1173$ و $1332\\ \\mathrm{keV}$ "
            "قله مجموع $2505.7\\ \\mathrm{keV}$ دارد و بازده هر دو خط کم می‌شود؟ وابستگی عامل تصحیح را به بازده کل بگویید و بنویسید چه اطلاعی لازم است.")
    ans = ("هر دو فوتون از یک هسته در زمان کوتاهی می‌آیند؛ اگر هر دو در بلور بنشینند، یک رویداد در $E_1+E_2$ ثبت می‌شود و از هر دو قله کم می‌شود. "
           "عامل کاهش $1-p\\,\\varepsilon_t$ است: $p$ احتمال گسیل فوتون هم‌زمان و $\\varepsilon_t$ بازده کل آن در بلور؛ برای تصحیح، "
           "بازده کل و طرح فروپاشی لازم است، و با دور کردن چشمه از بلور هر دو کوچک می‌شوند (قاعده $\\varepsilon^2$ در جمع).")
    return Exercise(4, text, ans)


def ex_design_mo():
    text = ("**طراحی باز.** یک برنامه اندازه‌گیری مفهومی برای آشکار کردن $^{99}\\mathrm{Mo}$ در نمونه‌ای از شویه $^{99m}\\mathrm{Tc}$ با [HPGe]{.ltr} پیشنهاد کنید: "
            "خط و دلیل انتخابش، نقش سرب، تعریف شاهد، $L_C$ و $L_D$ و زمان شمارش، و بودجه عدم قطعیت. هر انتخاب را با عددی از فصل توجیه کنید "
            "(روش اجرایی و حد پذیرش خواسته نمی‌شود).")
    ans = ("معیار پاسخ کامل: (۱) خط $739.5\\ \\mathrm{keV}$ ($I=0.122$) چون خط $140.5\\ \\mathrm{keV}$ محصول ($^{99m}\\mathrm{Tc}$) و پیوستار کامپتون آن همه در انرژی‌های پایین‌ترند و زیر این خط زمینه نمی‌سازند. "
           "(۲) سرب $6\\ \\mathrm{mm}$ برای کم کردن زمان مرده از $140.5\\ \\mathrm{keV}$ ($10^{-7}$ عبور) در برابر $0.515$ در $739.5$. "
           "(۳) شاهد از پنجره‌های کناری همان طیف ($\\varrho=0.5$) نه آشکارساز خالی. (۴) $L_C=1.645\\sigma_0$ و $L_D=k^2+2L_C$ و تبدیل به بکرل با @eq-ch30-mda؛ "
           "نمایش اثر زمان ($27.1\\to12.3\\ \\mathrm{Bq}$ با ۴ برابر زمان) و گزارش نسبت فعالیت‌ها با پایه. (۵) بودجه: شمارش، بازده برازش‌شده، سرب، هندسه، زمان مرده؛ "
           "و بازنگری فرض‌ها (پیوستار نمونه، هم‌زمانی درست).")
    return Exercise(5, text, ans, design=True)


def ex_design_budget():
    text = ("**طراحی باز.** برای گزارش فعالیت یک سری ساخت $^{177}\\mathrm{Lu}$ با دو روش (دزکالیبراتور و [HPGe]{.ltr}) یک بودجه عدم قطعیت مشترک بسازید: "
            "مدل هر روش، ورودی‌های مشترک (چشمه مرجع، نیمه‌عمر، زمان) و غیرمشترک، همبستگی‌ها، ترکیب و گسترش، و مقایسه دو روش. "
            "بگویید کدام ورودی غالب است و چه آزمایشی آن را کم می‌کند.")
    ans = ("معیار پاسخ کامل: (۱) دو مدل @eq-ch30-hpge-model و @eq-ch30-dc-model و ورودی‌ها با نوع الف/ب و تصادفی/سیستماتیک. (۲) چشمه مرجع و زمان واپاشی مشترک "
           "و بازده برازش‌شده همبسته بین خط‌ها: جمله کوواریانس؛ ضریب هندسه (ظرف و جای ویال) و سهم ایزومر در جریان دزکالیبراتور. (۳) $u_c$ و $U$ ($k=2$ یا با ولش–ساترثویت اگر درجه آزادی مؤثر کم باشد). "
           "(۴) اختلاف بهنجار $z$ با و بدون همبستگی و توضیح این‌که هم‌خوانی دو نتیجه خطای مشترک آن‌ها را نشان نمی‌دهد. (۵) ورودی غالب سیستماتیک است (تنظیم یا بازده) و با کالیبراسیون مستقل کم می‌شود، نه با تکرار.")
    return Exercise(5, text, ans, design=True)


def build():
    return [ex_currie(), ex_decay(), ex_share(), ex_concept(),
            ex_misread(), ex_roi(), ex_fwhm(), ex_activity(),
            ex_halflife(), ex_growth(), ex_budget(), ex_ad(),
            ex_en(), ex_design_mo(), ex_design_budget()]


if __name__ == "__main__":
    ex = build()
    write(30, "اندازه‌گیری رادیونوکلئید و فیزیک کنترل کیفیت",
          "پانزده تمرین زیر در پنج سطح مرتب شده‌اند. تمرین‌های «طراحی باز» یک پاسخ یکتا ندارند؛ معیار پاسخ کامل آن‌ها در پیوست @sec-app-g آمده است. "
          "داده‌ها از پیوست‌های @sec-app-c و @sec-app-d خوانده می‌شوند؛ هر ورودی که با «مقدار فرضی آموزشی» آمده فقط برای تمرین است. "
          "هیچ تمرینی حد پذیرش، تنظیم یا روش اجرایی نمی‌خواهد. همه پاسخ‌های عددی آموزشی‌اند. نتیجه آموزشی — مقدار طراحی نیست.",
          ex, [])
    import os
    g = os.path.join(os.path.dirname(__file__), "..", "..", "appendices", "G", "_G-ch30.qmd")
    with open(g, encoding="utf-8", newline="") as fh:
        txt = fh.read()
    mark = "<!-- GENERATED by companion/ch30/exercises.py; do not edit. -->\n\n"
    note = "همه پاسخ‌های عددی این فصل مقدار آموزشی‌اند. نتیجه آموزشی — مقدار طراحی نیست.\n\n"
    if note not in txt:
        txt = txt.replace(mark, mark + note, 1)
        with open(g, "w", encoding="utf-8", newline="") as fh:
            fh.write(txt)

