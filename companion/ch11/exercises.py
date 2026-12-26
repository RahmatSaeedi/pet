"""Chapter 11 exercises and answers (D-006). Every number below is computed.

Inputs are register values (benchmark data, tag b) or the chapter's teaching
assumptions (tag c). The answers of the lessons' self-tests live in the
chapter summary, so no self-check block is written here.

v5 (readability rewrite): same fifteen problems, same order and same numbers
as the first draft; new wording. All strings with LaTeX are raw strings.

    python companion/ch11/exercises.py
"""
from __future__ import annotations

import math

from common import R, model, eir_fuel, hrr_solution, axial, xs, data
from homayoun.exercises import Exercise, write
from slabs import bare_1g
from targets import target, positions, thermal_factor

import l_tilt
import l_twobox
import we3_targets
import we6_rods
import we7_positions


def m(x, spec):
    """A number as inline mathematics."""
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        s = a + r"\times10^{" + str(int(b)) + "}"
    return f"${s}$"


PCM = " [pcm]{.ltr}"


def level1(beta):
    ex = []
    s = hrr_solution()
    pos = positions(s["mesh"])
    a2 = {p: model.values_at(s, *xy)[1][1] for p, xy in pos.items()}
    ref = a2["P1"]
    ex.append(Exercise(
        1, r"یک نوترون حرارتی در مرکز تله شار رآکتور همایون ([P1]{.ltr}) است و یکی در گام دوم آب بازتابنده "
           r"([P5]{.ltr}). (الف) بدون محاسبه بگویید کدام اهمیت بیشتری دارد و چرا. (ب) نسبت اهمیت حرارتی "
           r"[P5]{.ltr} و [P3]{.ltr} (گرافیت) به [P1]{.ltr} را از @tbl-ch11-handover بخوانید. چرا [P3]{.ltr}، "
           r"که بیرون از سوخت است، اهمیت زیادی دارد؟",
        r"(الف) نوترون [P1]{.ltr}. سوخت در همه طرف آن است و احتمال رسیدنش به سوخت بسیار بیشتر است. بیشتر نوترون‌های "
        r"حرارتی [P5]{.ltr} پیش "
        r"از رسیدن به سوخت در آب جذب می‌شوند. (ب) " + m(a2["P5"] / ref, ".3f") + " و "
        + m(a2["P3"] / ref, ".3f")
        + r". گرافیت نوترون حرارتی را کم جذب می‌کند؛ پس بیشتر آن‌ها سرانجام به سوخت کناری می‌رسند "
          r"(@sec-ch11-c-balance)."))
    w = -45e-5
    ex.append(Exercise(
        1, r"(الف) ارزش $-45$ [pcm]{.ltr} را به دلار و سنت بنویسید. (ب) $0.5$ دلار چند [pcm]{.ltr} است؟ "
           r"$\beta_\mathrm{eff}=0.007275$ است، از محاسبه [ANL]{.ltr} برای سوخت کم‌غنا.",
        "(الف) " + m(w / beta, ".4f") + " دلار یا " + m(100 * w / beta, ".2f") + " سنت. (ب) "
        + m(0.5 * beta * 1e5, ".1f") + PCM + " (@eq-ch11-dollar)."))
    k0, k1 = 1.0500, 1.0300
    drho = model.rho(k1) - model.rho(k0)
    ex.append(Exercise(
        1, r"ضریب تکثیر از $1.0500$ به $1.0300$ می‌رسد. $\Delta k$ و $\Delta\rho$ را حساب کنید. برای به دست آوردن "
           r"ارزش به دلار، کدام یک را باید بر $\beta_\mathrm{eff}$ تقسیم کرد؟",
        r"$\Delta k=" + format(k1 - k0, ".4f") + r"$ و $\Delta\rho=1/k_0-1/k_1=" + format(drho, ".5f")
        + r"$ (@eq-ch11-drho). $\Delta\rho$ را تقسیم می‌کنیم: " + m(drho / beta, ".2f")
        + r" دلار. دو عدد با ضریب $k_0k_1=" + format(k0 * k1, ".4f") + r"$ از هم فرق دارند."))
    return ex


def level2():
    ex = []
    m1, a, _ = bare_1g()
    k50, k60 = model.bare_slab_k(m1, 50.0), model.bare_slab_k(m1, 60.0)
    ex.append(Exercise(
        2, r"تیغه برهنه تک‌گروهی @sec-ch11-b-thin این ثابت‌ها را دارد: $D=" + format(m1.D[0], ".4f")
           + r"$ سانتی‌متر، $\Sigma_a=" + format(m1.sa[0], ".6f") + r"$ و $\nu\Sigma_f="
           + format(m1.nsf[0], ".6f")
           + r"$ بر سانتی‌متر. (الف) $k$ را برای پهنای ۵۰ و ۶۰ سانتی‌متر حساب کنید. (ب) اهمیت نوترون در این تیغه چه "
             r"شکلی دارد و چرا؟",
        r"(الف) $k=\nu\Sigma_f/\left[\Sigma_a+D(\pi/a)^2\right]$؛ " + m(k50, ".5f") + " و " + m(k60, ".5f")
        + r". (ب) همان کسینوس شار. عملگر پخش تک‌گروهی با شرط مرزی شار صفر خودالحاقی است (@sec-ch11-d-operator، "
          r"@exm-ch11-we1)."))
    M = [[0.9, 0.4], [0.2, 0.3]]
    k, k2, v, u = l_twobox.eigen(M)
    k0, _, v0, u0 = l_twobox.eigen(R("ch11.twobox_matrix"))
    ex.append(Exercise(
        2, r"در رآکتور دوسلولی @sec-ch11-c-twobox، هر نوترون لبه در نسل بعد $0.4$ نوترون در مرکز به جا می‌گذارد، "
           r"به‌جای $0.3$. بقیه درایه‌ها ثابت‌اند. $k$، نسبت جمعیت لبه به مرکز و نسبت اهمیت لبه به مرکز را با دست حساب "
           r"کنید. کدام یک از دو نسبت بیشتر تغییر کرد و چرا؟",
        r"$k$ از " + m(k0, ".5f") + " به " + m(k, ".5f") + r" می‌رسد. نسبت جمعیت از " + m(v0[1], ".4f")
        + " به " + m(v[1], ".4f") + r" و نسبت اهمیت از " + m(u0[1], ".4f") + " به " + m(u[1], ".4f")
        + r". اهمیت لبه بیشتر تغییر کرد: درایه $m_{CE}$ می‌گوید یک نوترون لبه چند نوترون در مرکز به جا می‌گذارد و "
          r"مستقیم در معادله اهمیت لبه می‌آید (@eq-ch11-left)."))
    fr = eir_fuel(0.0)
    kinf = model.kinf_two_group(fr)
    ex.append(Exercise(
        2, r"سوخت تازه رآکتور همایون را در محیط بی‌نهایت در نظر بگیرید. ثابت‌های دوگروهی آن در @tbl-ch10-constants است. "
           r"$k_\infty$، نسبت شار $\phi_2/\phi_1=\Sigma_{12}/\Sigma_{a2}$ و نسبت اهمیت "
           r"$\phi_2^\dagger/\phi_1^\dagger=\nu\Sigma_{f2}/(k_\infty\Sigma_{a2})$ را حساب کنید. چرا $k$ در نسبت اهمیت "
           r"هست و در نسبت شار نیست؟",
        r"$k_\infty=" + format(kinf, ".4f") + r"$، $\phi_2/\phi_1=" + format(fr.s[0][1] / fr.sa[1], ".4f")
        + r"$ و $\phi_2^\dagger/\phi_1^\dagger=" + format(fr.nsf[1] / (kinf * fr.sa[1]), ".4f")
        + r"$. چشمه اهمیت حرارتی شکافت است و شکافت در معادله در $1/k$ ضرب می‌شود. چشمه شار حرارتی کندشدن نوترون‌های سریع است و "
          r"ضریب $1/k$ ندارد (@sec-ch11-d-twogroup)."))
    # Ex 7: neutron temperature at FIXED neutron density (Ch 6 g(T) of Lu-176)
    gT = we3_targets.ch6_lu_g()
    sig0 = xs("Lu-176", "sigma_g")
    T0 = float(data.nuclear()["neutron_xs"]["conventions"]["T0_K"]["value"])
    temps = (20, 38, 60)

    def sig2(tc):
        return gT[tc] * sig0 * math.sqrt(math.pi) / 2 * math.sqrt(T0 / (tc + 273.15))

    _, _, sens = we3_targets.sensitivity()
    w_t = [model.pcm(w) for lab, w in sens if lab.startswith("same n")]
    ex.append(Exercise(
        2, r"ضریب وستکات $g$ لوتسیم ۱۷۶ در ۲۰، ۳۸ و ۶۰ درجه سلسیوس به ترتیب " + m(gT[20], ".4f") + "، "
           + m(gT[38], ".4f") + " و " + m(gT[60], ".4f")
           + r" است. فصل @sec-ch06 این سه مقدار را از یک کتابخانه داده حساب کرده است؛ مقدار $1.758$ در درس از جدول "
             r"اطلس می‌آید و سه درصد بیشتر است. (الف) با @eq-ch11-group-xs، $\sigma_2$ را در هر سه دما حساب کنید. (ب) چگالی "
             r"نوترون ثابت است. آهنگ جذب هر اتم در ۳۸ و ۶۰ درجه چند برابر ۲۰ درجه است؟ (ج) چرا مقایسه سه $\sigma_2$ "
             r"به‌تنهایی جواب (ب) را نمی‌دهد؟ برای مس، با $g=1$، چه می‌شود؟",
        "(الف) " + "، ".join(m(sig2(t), ".0f") for t in temps) + r" بارن. (ب) آهنگ $g\sigma_0v_0n$ است، پس فقط $g$ "
        r"می‌ماند: " + m(gT[38] / gT[20], ".4f") + " و " + m(gT[60] / gT[20], ".4f")
        + r". ارزش هدف @exm-ch11-we3 به " + m(w_t[0], ".2f") + " و " + m(w_t[1], ".2f") + PCM
        + r" می‌رسد. (ج) $\sigma_2$ ضریب $\sqrt{T_0/T}$ دارد و شار گروهی $n\bar v$ با $\sqrt T$ زیاد می‌شود. هر دو باید "
          r"در یک دما باشند. برای مس، آهنگ با دما تغییر نمی‌کند. برای لوتسیم ۱۷۶ زیاد می‌شود، چون تشدیدی در "
          r"$0.14$ الکترون‌ولت دارد (@sec-ch06-g-westcott)."))
    return ex


def level3(beta):
    ex = []
    s = hrr_solution()
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    pos = positions(s["mesh"])
    th = data.abundance("Lu-176")
    lu = target("Lu")
    n_lu = sum(p[1] for p in lu["parts"][:2])
    scale = 0.050 / R("ch11.targets")["Lu"]["mass_g"]
    s176 = (n_lu * scale * th * xs("Lu-176", "sigma_g") * xs("Lu-176", "g_g")
            * thermal_factor() * 1e-24)
    s175 = (n_lu * scale * (1 - th) * xs("Lu-175", "sigma_g") * xs("Lu-175", "g_g")
            * thermal_factor() * 1e-24)
    s_nat = s176 + s175
    w_nat = model.point_worth(s, pos["P1"], (0.0, s_nat), ax)
    ex.append(Exercise(
        3, r"به‌جای هدف غنی‌شده @exm-ch11-we3، پنجاه میلی‌گرم اکسید لوتسیم **طبیعی** در مرکز تله شار می‌گذاریم. فراوانی "
           r"طبیعی لوتسیم ۱۷۶ " + m(100 * th, ".2f") + r" درصد است و بقیه لوتسیم ۱۷۵ است، با $\sigma_0="
           + format(xs("Lu-175", "sigma_g"), ".1f") + r"$ بارن و $g=" + format(xs("Lu-175", "g_g"), ".3f")
           + r"$. ارزش جذب گروه حرارتی هدف را حساب کنید. جرم مولی را برابر هدف غنی‌شده بگیرید. جرم پنج برابر شده است؛ "
             r"چرا قدر مطلق ارزش کمتر است؟",
        m(model.pcm(w_nat), ".2f") + PCM + " یا " + m(100 * w_nat / beta, ".3f")
        + r" سنت. فقط " + m(100 * th, ".2f") + r" درصد لوتسیم طبیعی لوتسیم ۱۷۶ است. قدرت جذب لوتسیم ۱۷۶ "
        + m(s176, ".5f") + " و لوتسیم ۱۷۵ " + m(s175, ".5f")
        + r" سانتی‌متر مربع است. پس " + m(100 * s175 / s_nat, ".0f")
        + r" درصد جذب در لوتسیم ۱۷۵ است و لوتسیم ۱۷۷ تولید نمی‌کند."))
    m1, _, _ = bare_1g()
    sd = R("ch11.thin_absorber")
    s_ = sd[0] * sd[1]
    a = 100.0
    c2 = l_tilt.mode_coeff(m1, a, s_, a / 4, 2)
    k1 = model.bare_slab_k(m1, a)
    k2 = m1.nsf[0] / (m1.sa[0] + m1.D[0] * (2 * math.pi / a) ** 2)
    x1 = math.sin(math.pi / 4)
    ex.append(Exercise(
        3, r"(درس تکمیلی کج‌شدن شار را لازم دارد.) لایه @sec-ch11-i-tilt، با قدرت $" + format(s_, ".3f")
           + r"$، در یک‌چهارم پهنای تیغه‌ای صد سانتی‌متری است. (الف) $c_2$ را از @eq-ch11-modes و نسبت $k_2/k_1$ را "
             r"حساب کنید. (ب) فقط مُد اول و دوم را نگه دارید. نسبت شار در $a/4$ به شار در $3a/4$ چقدر می‌شود؟ با دو تیغه "
             r"@tbl-ch11-tilt مقایسه کنید.",
        r"(الف) $c_2=" + format(c2, ".4f") + r"$، دو برابر تیغه ۵۰ سانتی‌متری، و $k_2/k_1=" + format(k2 / k1, ".3f")
        + r"$. (ب) $X_1$ در هر دو نقطه $0.7071$ است و $X_2$ یک و منفی یک. نسبت $(0.7071+c_2)/(0.7071-c_2)="
        + format((x1 + c2) / (x1 - c2), ".3f") + r"$ است، میان دو تیغه درس."))
    sig, n0 = R("hrr_safety11.mc_fresh_sigma")[0], R("hrr_safety11.mc_histories")
    n20 = model.histories_needed(sig, n0, 20e-5, 3.0)
    ex.append(Exercise(
        3, r"می‌خواهیم ارزش بیست [pcm]{.ltr} را در سطح سه انحراف معیار با دو اجرای مونت‌کارلو از صفر جدا کنیم. آمار همان "
           r"محاسبه [ANL]{.ltr} است: $\sigma_k=" + format(sig, ".5f")
           + r"$ با صد هزار تاریخچه. (الف) چند تاریخچه در هر اجرا لازم است؟ (ب) ضریب همبستگی دو اجرا $0.9$ باشد. این "
             r"تعداد چند برابر کم می‌شود؟",
        "(الف) " + m(n20, ".1e") + r" (@eq-ch11-histories). (ب) " + m(1 / (1 - 0.9), ".0f")
        + r" برابر: واریانس تفاضل $2\sigma^2(1-r)$ است (@eq-ch11-var-diff) و $1-r=0.1$."))
    W = abs(we6_rods.solve()[5][0][2])
    Ht = H + 2 * delta
    ex.append(Exercise(
        3, r"قدر مطلق ارزش کل میله‌ای $" + format(model.pcm(W), ".0f")
           + r"$ [pcm]{.ltr} است. میله تا عمق $z=19$ سانتی‌متر از مرز برون‌یابی‌شده وارد قلب شده است. ارتفاع برون‌یابی‌شده $"
           + format(Ht, ".0f") + r"$ سانتی‌متر است، پس $" + format(19 - delta, ".0f")
           + r"$ سانتی‌متر میله در ارتفاع فعال سوخت است. با @eq-ch11-scurve و @eq-ch11-diff-worth، قدر مطلق ارزش انتگرالی و ارزش "
             r"دیفرانسیلی را حساب کنید. "
             r"چرا ارزش دیفرانسیلی در این عمق کمتر از میانه قلب است؟",
        r"$F(19)=" + format(model.rod_integral_fraction(19, Ht), ".4f") + r"$، یعنی "
        + m(model.pcm(W) * model.rod_integral_fraction(19, Ht), ".0f") + PCM
        + r" (@eq-ch11-scurve). ارزش دیفرانسیلی " + m(model.pcm(W) * model.rod_differential_fraction(19, Ht), ".1f")
        + r" [pcm]{.ltr} بر سانتی‌متر است (@eq-ch11-diff-worth)، نصف میانه قلب. شار و اهمیت نزدیک بالای قلب هر دو "
          r"کمترند."))
    return ex, W, Ht


def level4(W, Ht):
    ex = []
    fo, mc, smc = -30.0, -41.0, 25.0
    ex.append(Exercise(
        4, r"برای یک نمونه، رابطه مرتبه اول $-30.0$ [pcm]{.ltr} می‌دهد و تفریق دو اجرای مونت‌کارلو $-41\pm25$ "
           r"[pcm]{.ltr}. آیا این دو با هم سازگارند؟ پیش از نتیجه‌گیری سه پرسش بنویسید که باید جواب بگیرند.",
        "اختلاف " + m(mc - fo, ".0f") + PCM + " است، یعنی " + m(abs(mc - fo) / smc, ".2f")
        + r" انحراف معیار؛ پس سازگارند. سه پرسش: آیا خطای مونت‌کارلو همبستگی نسل‌ها را به حساب آورده است "
          r"(@sec-ch11-i-mc)؟ آیا هر دو محاسبه یک هندسه و یک داده دارند؟ آیا آب بیرون‌رانده در هر دو هست "
          r"(@sec-ch11-g-displacement)؟ سازگاری این‌جا چیز زیادی نمی‌گوید، چون خطای مونت‌کارلو نزدیک خود ارزش است."))
    rows = we7_positions.solve()
    budget = 50.0
    nP1 = int(budget // abs(model.pcm(rows[0][3])))
    nP4 = int(budget // abs(model.pcm(rows[3][3])))
    ex.append(Exercise(
        4, r"دو چیدمان را با یک مقدار برابر کاهش واکنش‌پذیری مقایسه می‌کنیم: پنجاه [pcm]{.ltr}. این عدد فقط مبنای "
           r"مقایسه در این تمرین است، نه حد بهره‌برداری. با @tbl-ch11-handover و @exm-ch11-positions: در [P1]{.ltr} یا [P4]{.ltr} چند "
           r"هدف لوتسیم همین مقدار را کم می‌کنند و آهنگ جذب کل هر گزینه چقدر است؟ بعد چیدمانی ترکیبی پیشنهاد کنید و "
           r"دلیل بیاورید.",
        r"در [P1]{.ltr}، " + m(nP1, "d") + r" هدف با آهنگ کل " + m(nP1 * rows[0][5], ".2e")
        + r" بر ثانیه. در [P4]{.ltr}، " + m(nP4, "d")
        + r" هدف با " + m(nP4 * rows[3][5], ".2e")
        + r" بر ثانیه، اگر جا برایشان باشد. پاسخ کامل این‌ها را هم می‌سنجد: فعالیت ویژه لازم، تعداد جای واقعی در هر "
          r"جایگاه تابش، گرمای گاما در هدف، آبی که کپسول‌ها بیرون می‌رانند و اثر هدف‌های نزدیک بر یکدیگر.", design=True))
    c = R("ch11.compensation")
    slope = model.pcm(W) * model.rod_differential_fraction(c["depth_cm"], Ht)
    nread = math.ceil((3 * math.sqrt(2) * c["sigma_read_mm"] / 10 * slope / 5.0) ** 2)
    ex.append(Exercise(
        4, r"(درس تکمیلی @sec-ch11-h-measure را لازم دارد.) قدر مطلق ارزش نمونه‌ای حدود پنج [pcm]{.ltr} است و با روش "
           r"جبران اندازه گرفته می‌شود. داده‌ها همان @exm-ch11-compensation است. (الف) می‌خواهیم سهم خواندن جای میله در "
           r"عدم قطعیت، از یک‌سوم خود ارزش بیشتر نباشد. در هر حالت چند خواندن لازم است؟ (ب) تعداد خواندن را باز هم زیاد می‌کنیم. کدام منبع عدم قطعیت کم "
           r"نمی‌شود و برای کم کردن آن چه باید کرد؟",
        r"(الف) ارزش دیفرانسیلی " + m(slope, ".1f") + r" [pcm]{.ltr} بر سانتی‌متر است. خطای تفاضل دو میانگین "
        r"$\sqrt2\,\sigma/\sqrt n$ است و باید از $5/3$ [pcm]{.ltr} کمتر شود: دست‌کم " + m(nread, "d")
        + r" خواندن. (ب) خطای شکل منحنی میله. این خطا سیستماتیک است و نسبتی ثابت از ارزش است. فقط با ارزش دیفرانسیلی "
          r"بهتر کم می‌شود، از حل کامل یا از اندازه‌گیری منحنی در همان ناحیه. پاسخ کامل دو سهم مستقل را جدا می‌نویسد و "
          r"با جذر مجموع مربع‌ها ترکیب می‌کند.", design=True))
    return ex


def level5():
    s = hrr_solution()
    pos = positions(s["mesh"])
    _, pa = model.values_at(s, *pos["P1"])
    ratio = pa[1] / pa[0]
    return [Exercise(
        5, r"در حجم کوچک $V$ پیرامون یک نقطه، فقط $\Sigma_{12}$ به اندازه $\Delta\Sigma_{12}$ تغییر می‌کند. (الف) از "
           r"@eq-ch11-first-order شروع کنید و $\Delta\rho$ را به دست آورید. نشان دهید علامت آن به "
           r"$\phi_2^\dagger-\phi_1^\dagger$ بستگی دارد. (ب) در مرکز تله شار $\phi_2^\dagger/\phi_1^\dagger$ برابر $"
           + format(ratio, ".3f")
           + r"$ است. با کم شدن آب در آن‌جا، این جمله چه علامتی دارد؟",
        r"(الف) $\Sigma_{12}$ در دو درایه $\mathcal M$ هست: $+\Sigma_{12}$ در سطر اول، ستون اول و $-\Sigma_{12}$ در "
        r"سطر دوم، ستون اول. پس $\langle\boldsymbol\phi^\dagger,\Delta\mathcal M\boldsymbol\phi\rangle="
        r"V\Delta\Sigma_{12}\,\phi_1(\phi_1^\dagger-\phi_2^\dagger)$ و "
        r"$\Delta\rho=V\Delta\Sigma_{12}\,\phi_1(\phi_2^\dagger-\phi_1^\dagger)/P$، همان @eq-ch11-term-rem. (ب) "
        r"$\phi_2^\dagger-\phi_1^\dagger$ منفی است و $\Delta\Sigma_{12}$ هم منفی؛ پس جمله **مثبت** است. اثر کل "
        r"کم شدن آب، جمله‌های جذب و نشت را هم دارد (@sec-ch11-g-displacement).")]


def build():
    beta = R("hrr.beta_eff")
    ex = level1(beta) + level2()
    l3, W, Ht = level3(beta)
    return ex + l3 + level4(W, Ht) + level5()


if __name__ == "__main__":
    write(11, "نظریه اختلال، شار الحاقی و ارزش واکنش‌پذیری",
          r"پانزده تمرین در پنج سطح، از مفهوم تا طراحی باز. تمرین‌های طراحی باز یک جواب ندارند؛ برای آن‌ها در "
          r"پیوست @sec-app-g ویژگی‌های یک پاسخ کامل آمده است. همه عددها آموزشی‌اند.",
          build(), [])
