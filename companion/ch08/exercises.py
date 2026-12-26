"""Chapter 8 exercises and answers (D-006). Every number below is computed.

The answers of the lessons' self-tests live in the chapter summary
(_08-w2-summary.qmd), so no self-check block is written here.
All Persian strings that hold LaTeX are raw strings (D-959); a computed
number enters a text through a <name> mark, never by typing.

    python companion/ch08/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

from common import (MASS_RATIO, data, dilution_u238, lamarsh, mixture, model, moderator, nxv,
                    u238_resonances, xs_func)
from homayoun.exercises import Exercise, write
import we2_resonance
import we8_epithermal

FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def m(x, spec=".2f", unit=""):
    """A number in math mode, Latin digits."""
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        s = a + r"\times10^{" + str(int(b)) + "}"
    return "$" + s + (r"\ \mathrm{" + unit + "}" if unit else "") + "$"


def fa(x, spec=".0f"):
    """A plain number for Persian prose."""
    return format(x, spec).translate(FA)


def fill(text, **kw):
    """Replace every <name> of a raw text by the computed string."""
    for k, v in kw.items():
        if f"<{k}>" not in text:
            raise ValueError(f"no mark <{k}> in the text")
        text = text.replace(f"<{k}>", v)
    if "<" in text:
        raise ValueError("a mark was left unfilled: " + text[text.index("<"):][:40])
    return text


def scatter(name):
    """Sigma_s and xi-bar of a moderator at 1 eV."""
    comp = moderator(name)["nuclides"]
    s = [N * model.BARN * float(xs_func(n)(1.0)) for n, N in comp]
    return sum(s), model.xi_mixture(s, [model.xi(MASS_RATIO[n]) for n, _ in comp])


def level1():
    ex = []
    ss, xb = scatter("Be")
    t1 = model.slowing_down_time(1 / ss, xb, 2e6, 1.0)
    t10 = model.slowing_down_time(1 / ss, xb, 10.0, 1.0)
    ex.append(Exercise(1, (
        r"نوترونی با انرژی $2\ \mathrm{MeV}$ در بریلیم کند می‌شود. (الف) تا $1\ \mathrm{eV}$ به‌طور "
        r"میانگین چند برخورد انجام می‌دهد؟ (ب) پیش از حساب حدس بزنید چند درصد زمان کندشدن میان "
        r"$10$ و $1\ \mathrm{eV}$ می‌گذرد. بعد با @eq-ch08-slowing-time حساب کنید. (ج) این درصد برای "
        r"گرافیت چقدر است؟ $\xi=0.208$ و $\Sigma_s=0.761\ \mathrm{cm^{-1}}$ را به کار ببرید."),
        fill(r"(الف) <n> برخورد. (ب) کل زمان <t1> و زمان میان $10$ و $1\ \mathrm{eV}$ برابر <t10> "
             r"است: <pc> درصد. (ج) همان <pc> درصد. زمان با $1/v$ متناسب است، پس این نسبت برابر است با "
             r"$1-1/\sqrt{10}$ و به $\xi$ و $\Sigma_s$ بستگی ندارد. بیشتر برخوردها بالاتر "
             r"از $10\ \mathrm{eV}$ رخ می‌دهد، ولی بیشتر زمان پایین‌تر از آن می‌گذرد.",
             n=fa(model.collisions(2e6, 1.0, xb)), t1=m(t1 * 1e6, ".1f", r"\mu s"),
             t10=m(t10 * 1e6, ".1f", r"\mu s"), pc=fa(100 * t10 / t1))))

    sg, xg = scatter("graphite")
    S = 1.0e12
    ex.append(Exercise(1, (
        r"گرافیت بی‌نهایت و بدون جذب است و چشمه شکافت یکنواخت آن $10^{12}$ نوترون بر سانتی‌متر مکعب بر "
        r"ثانیه است. توان کندکنندگی $0.0605\ \mathrm{cm^{-1}}$ است. شار در واحد لتارژی و شار در واحد "
        r"انرژی را در $1$ و در $10\ \mathrm{eV}$ حساب کنید (@eq-ch08-asym-flux). کدام‌یک با انرژی تغییر "
        r"می‌کند؟ اگر چشمه دو برابر شود چه؟"),
        fill(r"$\phi(u)=q/(\xi\Sigma_s)$ در هر دو انرژی <pu> است. شار در واحد انرژی $\phi(u)/E$ است: "
             r"<p1> بر الکترون‌ولت در $1\ \mathrm{eV}$ و یک‌دهم آن در $10\ \mathrm{eV}$. با دو برابر شدن "
             r"چشمه، هر دو شار در هر دو انرژی دو برابر می‌شوند.",
             pu=m(S / (xg * sg), ".2e", r"cm^{-2}\,s^{-1}"), p1=m(S / (xg * sg), ".2e", r"cm^{-2}\,s^{-1}"))))

    ex.append(Exercise(1, (
        r"کسی می‌گوید: «انرژی نوترون در هر برخورد کم می‌شود. پس چگالی کندشدن هم در انرژی‌های پایین کمتر "
        r"است.» در محیطی بی‌نهایت و بدون جذب، درباره این دو کمیت جداگانه پاسخ دهید: چگالی کندشدن $q(E)$ و شار "
        r"$\phi(E)$. چه چیزی $q$ را کم می‌کند؟ از @eq-ch08-q-balance کمک بگیرید."),
        (r"$q(E)$ تعداد نوترون‌هایی است که در هر ثانیه و در هر سانتی‌متر مکعب از انرژی $E$ می‌گذرند، نه "
         r"انرژی آن‌ها. بدون جذب و نشت، هر نوترونی که کند می‌شود از همه انرژی‌های پایین‌تر هم می‌گذرد؛ پس "
         r"$q$ زیر چشمه ثابت است. فقط جذب و نشت آن را کم می‌کنند. $\phi(E)$ در همان محیط با $1/E$ زیاد "
         r"می‌شود، چون افزایش لتارژی در هر برخورد به انرژی بستگی ندارد و بازه‌های انرژی در پایین باریک‌ترند.")))

    c, u = 1 / 1.02, math.log(1e4)
    exact, weak = c * math.exp(-(1 - c) * u), math.exp(-0.02 * u / 1.02)
    ex.append(Exercise(1, (
        r"در هیدروژن با نسبت ثابت $\Sigma_a/\Sigma_s=0.02$، چشمه نوترون $10\ \mathrm{keV}$ است. احتمال "
        r"رسیدن به $1\ \mathrm{eV}$ را با رابطه دقیق @eq-ch08-h-escape و با تقریب جذب ضعیف @eq-ch08-weak-q "
        r"حساب کنید. اختلاف دو پاسخ از کجا می‌آید؟"),
        fill(r"$c=1/1.02$ و $u=<u>$ است. رابطه دقیق: <ex>. تقریب جذب ضعیف: <we>. نسبت دو پاسخ دقیقاً $c$ است. "
             r"نوترون چشمه در همان انرژی $10\ \mathrm{keV}$ نخستین برخوردش را انجام می‌دهد و با احتمال $1-c$ "
             r"در آن جذب می‌شود. تقریب جذب ضعیف فقط جذب هنگام کندشدن را می‌شمارد و این نخستین برخورد را ندارد.",
             u=format(u, ".2f"), ex=m(exact, ".3f"), we=m(weak, ".3f"))))
    return ex


def level2():
    ex = []
    tau = float(lamarsh("fast_group", "H2O")["tau_cm2"])
    R = 10.0
    # P(r > R) of the Gaussian kernel: erfc(x) + 2x/sqrt(pi) exp(-x^2), x = R/(2 sqrt(tau))
    x = R / (2 * math.sqrt(tau))
    out = math.erfc(x) + 2 * x / math.sqrt(math.pi) * math.exp(-x * x)
    ex.append(Exercise(2, (
        r"چشمه نقطه‌ای نوترون سریع در آب است و $\tau=27\ \mathrm{cm^2}$. (الف) با هسته سن، چه کسری از "
        r"نوترون‌ها دورتر از $10\ \mathrm{cm}$ حرارتی می‌شوند (@eq-ch08-tail)؟ (ب) اگر $\tau$ دو برابر شود، همین کسر "
        r"در چه فاصله‌ای به دست می‌آید؟ بدون انتگرال دوباره پاسخ دهید."),
        fill(r"(الف) <p> درصد. ریشه میانگین مربع فاصله $\sqrt{6\tau}=<rms>$ سانتی‌متر است و بیش از نیمی از "
             r"نوترون‌ها دورتر از ده سانتی‌متر می‌روند. (ب) در <r2>. کسر فقط به نسبت $r/\sqrt\tau$ بستگی دارد؛ "
             r"پس با دو برابر شدن $\tau$، فاصله $\sqrt2$ برابر می‌شود.",
             p=fa(100 * out), rms=format(math.sqrt(6 * tau), ".1f"), r2=m(R * math.sqrt(2), ".1f", "cm"))))

    L2 = float(lamarsh("moderators_20C", "H2O")["L2_cm2"])
    M1, M2 = math.sqrt(L2 + 25.4), math.sqrt(L2 + 17.8)
    ex.append(Exercise(2, (
        r"سن فرمی آب از شبیه‌سازی $25.4$ و از نظریه سن $17.8\ \mathrm{cm^2}$ است و $L^2=8.1\ \mathrm{cm^2}$. "
        r"طول مهاجرت را با هر دو حساب کنید. خطای نظریه سن در $\tau$ چند درصد است و در $M$ چند درصد؟ چرا یکی "
        r"نیستند؟"),
        fill(r"$M=<a>$ و $<b>\ \mathrm{cm}$. خطا در $\tau$ سی درصد است و در $M$ <e> درصد. دو علت دارد: "
             r"$L^2$ در هر دو محاسبه یکی است و خطا ندارد، و جذر گرفتن خطای نسبی کوچک را نصف می‌کند.",
             a=format(M1, ".2f"), b=format(M2, ".2f"), e=fa(100 * (1 - M2 / M1)))))

    res, awr, Rf = u238_resonances()
    E0, Gn, Gg = res[3]
    sd = dilution_u238(mixture())
    sp = 4 * math.pi * (Rf / 10) ** 2
    s0 = model.peak_sigma0(E0, Gn, Gg, awr)
    nr, wr = model.ri_nr_closed(E0, Gn, Gg, awr, sp + sd), model.ri_wr_closed(E0, Gn, Gg, awr, sd)
    E = np.linspace(0.8 * E0, 1.2 * E0, 400001)
    cap, el, spx = model.slbw(E, [res[3]], awr, Rf, 293.6)
    nr_hot = model.ri_numeric(E, cap, el, spx, sd, "NR")
    ex.append(Exercise(2, fill(
        r"این تمرین به درس تکمیلی @sec-ch08-f-wr نیاز دارد. تشدید $66.0\ \mathrm{eV}$ در $^{238}\mathrm{U}$ "
        r"پهنای نوترونی $24.3$ و پهنای تابشی $22.4\ \mathrm{meV}$ و سطح مقطع بیشینه <s0> بارن دارد. (الف) با @eq-ch08-ri-nr و @eq-ch08-ri-wr و "
        r"$\sigma_d=837\ \mathrm b$، انتگرال تشدید مؤثر را برای هسته ساکن حساب کنید. (ب) سارا می‌گوید: «@tbl-ch08-five "
        r"مقدار $3.2$ بارن را می‌دهد. تقریب تشدید پهن به آن نزدیک‌تر است، پس برای این تشدید همان تقریب "
        r"درست است.» با مقایسه پهنای عملی و بیشترین کاهش انرژی پاسخ دهید.", s0=m(s0, ".2e")),
        fill(r"(الف) تقریب تشدید باریک <nr> و تقریب تشدید پهن <wr> بارن؛ در رقت بی‌نهایت <inf> بارن. (ب) پهنای "
             r"عملی <gp> و بیشترین کاهش انرژی در برخورد با $^{238}\mathrm{U}$ برابر <loss> است، تقریباً پنج برابر. "
             r"پس تقریب تشدید باریک مناسب است. سارا دو دما را با هم مقایسه کرده است: جدول برای $293.6$ کلوین است و "
             r"رابطه‌های تحلیلی برای هسته ساکن. تقریب تشدید باریک با پهن‌شدگی دوپلر <hot> بارن می‌دهد. نزدیکی دو عدد همیشه نشانه درستی روش نیست.",
             nr=m(nr), wr=m(wr), inf=m(model.ri_infinite(E0, Gn, Gg, awr), ".1f"),
             gp=m((Gn + Gg) * math.sqrt(s0 / (sp + sd)), ".2f", "eV"),
             loss=m((1 - model.alpha(awr)) * E0, ".2f", "eV"), hot=m(nr_hot))))

    def parts(key):
        _, _, Sa1, Sa2, nf1, nf2, S12, kinf = data.reg("hrr_xs2g.fuel_leu_" + key)
        rem = Sa1 + S12
        return nf1 / rem, S12 / rem, nf2 / Sa2, (nf1 + nf2 * S12 / Sa2) / rem, kinf
    a, b = parts("bu0"), parts("bu48")
    ex.append(Exercise(2, (
        r"مؤسسه [EIR]{.ltr} برای سوختی که ۴۸ درصد $^{235}\mathrm{U}$ آن مصرف شده، این ثابت‌ها را داده است "
        r"[@iaea_tecdoc233]، همه بر حسب [cm⁻¹]{.ltr}:" "\n\n" r"$$" "\n"
        r"\begin{gathered}" "\n"
        r"\Sigma_{a1}=0.006746,\qquad \nu\Sigma_{f1}=0.003909,\qquad \Sigma_{12}=0.02374\\" "\n"
        r"\Sigma_{a2}=0.09726,\qquad \nu\Sigma_{f2}=0.1512" "\n"
        r"\end{gathered}" "\n" r"$$" "\n\n"
        r"$k_\infty$ را حساب کنید و با سوخت تازه "
        r"(@tbl-ch08-eir) مقایسه کنید. کاهش $k_\infty$ بیشتر از گروه حرارتی است یا از گروه سریع؟ آیا احتمال رسیدن "
        r"به گروه حرارتی هم تغییر کرده است؟"),
        fill(r"$k_\infty=<kb>$ در برابر <ka> برای سوخت تازه. جمله گروه حرارتی <dt> کم شده و جمله گروه سریع <df>. "
             r"پس بیشتر کاهش از گروه حرارتی است. احتمال رسیدن به گروه حرارتی تقریباً ثابت مانده است: "
             r"<pa> و <pb>. کندشدن را آب انجام می‌دهد و آب عوض نشده است؛ نسبت تولید به جذب سوخت عوض شده است.",
             kb=format(b[3], ".3f"), ka=m(a[3], ".3f"), dt=m(a[1] * a[2] - b[1] * b[2], ".3f"),
             df=m(a[0] - b[0], ".3f"), pa=m(a[1], ".3f"), pb=m(b[1], ".3f"))))

    B1, B2 = (3 * (math.pi / s) ** 2 for s in (50, 100))
    f = [(math.exp(-40 * B), 1 / (1 + 40 * B)) for B in (B1, B2)]
    ex.append(Exercise(2, (
        r"دو مکعب بدون بازتابنده داریم، با ضلع برون‌یابی‌شده $50$ و $100\ \mathrm{cm}$ و $\tau=40\ \mathrm{cm^2}$. "
        r"احتمال عدم نشت سریع را برای هر کدام با $e^{-B^2\tau}$ و با $1/(1+B^2\tau)$ حساب کنید. از این مقایسه درباره "
        r"کاربرد دو رابطه به چه قاعده‌ای می‌رسید؟"),
        fill(r"مکعب کوچک: $B^2=<b1>\ \mathrm{cm^{-2}}$ و احتمال‌ها <e1> و <g1>. مکعب بزرگ: $B^2$ یک‌چهارم است و احتمال‌ها "
             r"<e2> و <g2>. اختلاف از <d1> درصد به <d2> درصد رسید. برای $B^2\tau$ کوچک، هر دو رابطه به "
             r"$1-B^2\tau$ نزدیک می‌شوند و انتخاب رابطه مهم نیست. در قلب کوچک مهم است و باید در گزارش نوشته شود.",
             b1=format(B1, ".4f"), e1=m(f[0][0], ".3f"), g1=m(f[0][1], ".3f"), e2=m(f[1][0], ".3f"),
             g2=m(f[1][1], ".3f"), d1=fa(100 * (f[0][1] / f[0][0] - 1)),
             d2=fa(100 * (f[1][1] / f[1][0] - 1), ".1f"))))
    return ex


def level3():
    ex = []
    phi, sa, du = np.array([1.0, 3.0, 6.0]), np.array([0.002, 0.010, 0.040]), np.array([2.0, 3.0, 3.0])
    true, flat = float(phi @ sa / phi.sum()), float(du @ sa / du.sum())
    ex.append(Exercise(3, (
        r"سه گروه ریز پهنای لتارژی $2$، $3$ و $3$، شار گروهی $1$، $3$ و $6$ و $\Sigma_a$ برابر $0.002$، "
        r"$0.010$ و $0.040\ \mathrm{cm^{-1}}$ دارند. آن‌ها را به یک گروه فشرده کنید (@eq-ch08-collapse): یک بار با "
        r"همین شار و یک بار با طیف $1/E$. کدام ثابت آهنگ جذب را حفظ می‌کند؟ دیگری چند درصد خطا دارد؟"),
        fill(r"با شار همین مسئله <t>؛ آهنگ جذب $<t0>\times10=<rt>$ است و با جمع سه گروه برابر است. با طیف $1/E$، "
             r"شار هر گروه با پهنای لتارژی آن متناسب است و ثابت <fl> می‌شود: <e> درصد کمتر. طیف $1/E$ به گروه سوم، "
             r"که بیشترین جذب را دارد، وزن کمتری می‌دهد.",
             t=m(true, ".4f", "cm^{-1}"), t0=format(true, ".4f"), rt=format(true * 10, ".3f"),
             fl=m(flat, ".4f", "cm^{-1}"), e=fa(100 * (1 - flat / true)))))

    media, _ = we8_epithermal.solve()
    fm = dict(media)
    s0, g, I0 = nxv("Mo-98", "sigma_g"), nxv("Mo-98", "g_g"), nxv("Mo-98", "I_g")
    need = I0 * 0.9 / (0.1 * g * s0)
    ex.append(Exercise(3, (
        r"گروه سنجش می‌خواهد سهم نوترون‌های اپی‌ترمال از گیراندازی $^{98}\mathrm{Mo}$ کمتر از ده درصد باشد. "
        r"(الف) $f$ دست‌کم چقدر باید باشد؟ (ب) کدام کندکننده‌های @tbl-ch08-fmedia در حالت بی‌نهایت این شرط را برآورده "
        r"می‌کنند؟ (ج) اگر هدف تولید بیشترین $^{99}\mathrm{Mo}$ باشد، آیا این شرط را می‌خواهید؟"),
        fill(r"(الف) $f$ باید دست‌کم <need> باشد، چون $f=9Q_0$. (ب) فقط آب سنگین با <dw>. آب با <w>، بریلیم با <be> و "
             r"گرافیت با <gr> این شرط را حتی در حالت بی‌نهایت برآورده نمی‌کنند. (ج) نه. سهم کم اپی‌ترمال مقایسه "
             r"اندازه‌گیری‌ها را ساده می‌کند. برای تولید، مجموع دو آهنگ مهم است. در شار حرارتی ثابت، $f$ بزرگ‌تر یعنی "
             r"شار اپی‌ترمال کمتر و گیراندازی کمتر در $^{98}\mathrm{Mo}$.",
             need=m(math.ceil(need), ".0f"), w=m(fm["H2O"], ".0f"), be=m(fm["Be"], ".0f"), gr=m(fm["graphite"], ".0f"),
             dw=m(fm["D2O"], ".0f"))))

    d = we2_resonance.solve()
    res, awr, Rf = u238_resonances()
    E = np.logspace(math.log10(0.625), 3, 200000)
    I = [model.ri_numeric(E, *model.slbw(E, res, awr, Rf, T), d["s_d"], "NR") for T in (293.6, 400.0, 900.0, 1200.0)]
    fac = d["N8"] * model.BARN / d["xs"]
    # the reader has the printed, rounded inputs; the answers are made with the same ones
    I, fac = [round(float(x), 1) for x in I], round(fac, 5)
    c1, c2 = -fac * (I[1] - I[0]) / 106.4, -fac * (I[3] - I[2]) / 300.0
    r1, r2 = (-fac * (I[j] - I[i]) / (math.sqrt(b) - math.sqrt(a))
              for i, j, a, b in ((0, 1, 293.6, 400.0), (2, 3, 900.0, 1200.0)))
    ex.append(Exercise(3, fill(
        r"در مخلوط قلب و با تقریب تشدید باریک، انتگرال تشدید مؤثر $^{238}\mathrm{U}$ در چهار دما حساب شده است: "
        r"<i1> بارن در $293.6$ کلوین، <i2> در $400$، <i3> در $900$ و <i4> در $1200$ کلوین. ضریب این مخلوط "
        r"$N_{238}/(\xi\Sigma_p)=<fac>$ بر بارن است. (الف) ضریب دمای سوخت، $d\ln p/dT$، را در بازه اول و در بازه آخر "
        r"حساب کنید (@eq-ch08-dlnp). (ب) کسی ضریب دمای اتاق را برای سوخت $1000$ کلوین به کار می‌برد. جهت خطا چیست؟ "
        r"(ج) حالا تغییر $\ln p$ را بر تغییر $\sqrt T$ تقسیم کنید. چه می‌بینید؟",
        i1=m(I[0], ".1f"), i2=m(I[1], ".1f"), i3=m(I[2], ".1f"), i4=m(I[3], ".1f"), fac=format(fac, ".5f")),
        fill(r"(الف) <c1> و <c2> بر کلوین. (ب) اثر دوپلر را نزدیک به دو برابر زیاد نشان می‌دهد؛ این خطا در جهت "
             r"خوش‌بینی است. (ج) <r1> و <r2>؛ تقریباً برابرند. انتگرال تشدید مؤثر تقریباً با $\sqrt T$ زیاد می‌شود، "
             r"پس قدر مطلق ضریب دمای سوخت تقریباً با $1/\sqrt T$ کم می‌شود. پهنای دوپلر هم با $\sqrt T$ متناسب است.",
             c1=m(c1, ".1e"), c2=m(c2, ".1e"), r1=m(r1, ".2e"), r2=m(r2, ".2e"))))

    fw = float(data.reg("slowing08.mismatch_water_fraction"))
    mixB = mixture(fw)
    sdB = dilution_u238(mixB)
    cap, el, spx = model.slbw(E, res, awr, Rf, float(data.reg("slowing08.temperature_K")))
    IB = model.ri_numeric(E, cap, el, spx, sdB, "NR")
    xB = we2_resonance.xi_sigma_s(mixB, spx)
    pB = model.escape_probability(mixB["U-238"], IB, xB)
    ex.append(Exercise(3, (
        r"کسر حجمی آب مخلوط قلب را از ۵۷ به ۴۵ درصد برسانید و جای آن را با آلومینیم پر کنید؛ مقدار اورانیم عوض "
        r"نمی‌شود. سطح مقطع رقت $\sigma_d$، انتگرال تشدید مؤثر (تقریب تشدید باریک) و احتمال گریز از تشدید را حساب کنید. "
        r"با $\sigma_d$ کمتر، خودحفاظی بیشتر و $I_\text{eff}$ کمتر می‌شود. پس آیا $p$ زیاد می‌شود؟ برنامه `companion/ch08/we2_resonance.py` "
        r"کمکتان می‌کند."),
        fill(r"$\sigma_d$ از <sa> به <sb> بارن، $I_\text{eff}$ از <ia> به <ib> بارن و $p$ از <pa> به <pb> می‌رسد. "
             r"$p$ کم می‌شود. $I_\text{eff}$ <di> درصد کم شده، ولی توان کندکنندگی <dx> درصد کم شده است. در نمای "
             r"رابطه @eq-ch08-p-eff نسبت این دو می‌آید و مخرج بیشتر تغییر کرده است. توان کندکنندگی کمتر یعنی نوترون در "
             r"هر بازه لتارژی برخوردهای بیشتری با اورانیم انجام می‌دهد.",
             sa=m(d["s_d"], ".0f"), sb=m(sdB, ".0f"), ia=m(d["I"]["NR"], ".1f"), ib=m(IB, ".1f"),
             pa=m(d["p"]["NR"], ".3f"), pb=m(pB, ".3f"), di=fa(100 * (1 - IB / d["I"]["NR"])),
             dx=fa(100 * (1 - xB / d["xs"])))))
    return ex


def level4():
    return [
        Exercise(4, (
            r"در یک طرف قلب سی سانتی‌متر جا برای بازتابنده داریم و می‌خواهیم در همان بازتابنده دو هدف را پرتودهی کنیم: "
            r"$^{98}\mathrm{Mo}$ و $^{176}\mathrm{Lu}$. میان آب، گرافیت و بریلیم انتخاب کنید و در یک صفحه از انتخاب خود "
            r"دفاع کنید. @tbl-ch08-albedo، @tbl-ch08-we1 و @tbl-ch08-we8 را به کار ببرید."),
            (r"پاسخ خوب این‌ها را دارد: (۱) آلبدوی حرارتی هر ماده با ضخامت سی سانتی‌متر، نه ضخامت بی‌نهایت؛ (۲) "
             r"مقایسه ضخامت با $\sqrt{2\tau}$، چون بیشتر نوترون‌های نشتی سریع‌اند؛ (۳) نسبت $f$ جایگاه و اثر آن بر هر هدف: "
             r"مولیبدن با نوترون اپی‌ترمال هم گیراندازی می‌کند و لوتسیم تقریباً فقط با نوترون حرارتی؛ (۴) دست‌کم دو "
             r"معیار بیرون از این فصل، مانند هزینه و تغییر خواص ماده بر اثر تابش؛ (۵) یک جمله درباره این‌که چه نتیجه‌ای "
             r"انتخاب را عوض می‌کند؛ (۶) نام عددی که فقط محاسبه دوگروهی فصل @sec-ch10 می‌دهد."), design=True),
        Exercise(4, (
            r"برای برآورد آهنگ $^{98}\mathrm{Mo}(n,\gamma)^{99}\mathrm{Mo}$ در تله شار، روشی برای ساختن "
            r"ثابت‌های گروهی پیشنهاد کنید. ساختار گروهی، طیف وزن‌دهی، خودحفاظی هدف و دست‌کم سه آزمون را مشخص کنید. برای "
            r"هر آزمون بگویید دو محاسبه در چه چیزی با هم فرق دارند."),
            (r"پاسخ خوب این‌ها را دارد: (۱) مرزهایی که تشدیدهای اصلی $^{98}\mathrm{Mo}$ را از بقیه ناحیه اپی‌ترمال جدا "
             r"کند؛ (۲) طیف وزن‌دهی همان جایگاه، نه طیف سلول سوخت (@exm-ch08-weighting)؛ (۳) سطح مقطع رقت $^{98}\mathrm{Mo}$ در خود "
             r"هدف و خودحفاظی آن (@sec-ch08-f-dilution)؛ (۴) آزمون حفظ آهنگ واکنش پس از فشرده‌سازی، که فقط درستی حساب را "
             r"نشان می‌دهد؛ (۵) تکرار با گروه‌های بیشتر، که خطای ساختار گروهی را نشان می‌دهد؛ (۶) مقایسه با اندازه‌گیری یا "
             r"روشی با داده و معادله متفاوت؛ (۷) ثبت تصمیم مانند @exm-ch08-record."), design=True),
    ]


def build():
    return level1() + level2() + level3() + level4()


def main():
    write(8, "نظریه کندشدن نوترون و روش‌های چندگروهی",
          "پانزده تمرین، از یک حساب ساده تا تصمیمی که باید از آن دفاع کنید. سطح‌های ۱ و ۲ با کاغذ، ماشین‌حساب و "
          "جدول‌های فصل حل می‌شوند. در سطح ۳ برنامه‌های فصل کمکتان می‌کنند. دو تمرین آخر یک پاسخ درست ندارند؛ معیار "
          "پاسخ خوب در پیوست @sec-app-g آمده است، کنار پاسخ بقیه.",
          build(), [])


if __name__ == "__main__":
    main()
