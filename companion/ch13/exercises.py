"""Chapter 13 exercises and answers (D-006). Every number below is computed.

Inputs are register values (benchmark data, tag b) through common, the
chapter's model functions, or illustrative values stated in the exercise
text as «مقدار فرضی آموزشی». The «بررسی درک» answers live in the chapter
summary, so no self-check block is written here.

    python companion/ch13/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

from common import data, dollar, feedback, kin, model, thermal
from homayoun.exercises import Exercise, write

PCM = r"\mathrm{pcm}"
PCMK = r"\mathrm{pcm/K}"
MW = r"\mathrm{MW}"
MJ = r"\mathrm{MJ}"
SEC = r"\mathrm{s}"
MS = r"\mathrm{ms}"
HZ = r"\mathrm{Hz}"


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


def ex_drho():
    t = data.reg("hrr_safety13.anl_water_temp_leu")
    k0, k1 = t["keff"][1], t["keff"][3]          # 38 and 75 C
    d = model.drho_from_k(k0, k1)
    c = d / (75 - 38)
    text = ("جدول دمای آب محک (پیوست @sec-app-d) برای $k$ در دمای $38$ درجه "
            + mq(k0, ".5f") + " و در دمای $75$ درجه " + mq(k1, ".5f") + " می‌دهد. (الف) با "
            "@eq-ch13-drho-k تغییر واکنش‌پذیری را به [pcm]{.ltr} حساب کنید. "
            "(ب) ضریب میانگین را به [pcm]{.ltr} و به سنت بر درجه بدهید. (پ) اگر به "
            "اشتباه $\\Delta k$ را به‌جای $\\Delta\\rho$ بگذارید، چند درصد خطا "
            "می‌کنید؟")
    dk = k1 - k0
    ans = ("(الف) " + mq(d * 1e5, ".1f", PCM) + ". (ب) " + mq(c * 1e5, ".3f", PCMK)
           + "، یعنی " + mq(c / dollar() * 100, ".3f") + " سنت بر درجه. (پ) "
           "$\\Delta k=" + num(dk * 1e5, ".1f") + r"\times10^{-5}$؛ اختلاف "
           + mq((dk / d - 1) * 100, ".2f") + " درصد، تقریباً $k_0k_1-1$.")
    return Exercise(1, text, ans)


def ex_jump():
    k = kin()
    rows = []
    for rd in (0.2, -1.0):
        rows.append((rd, 1 / (1 - rd), max(model.inhour_roots(rd * k.beta, k))))
    text = ("برای قلب محک، (الف) جهش آنی پس از پله‌های $+0.2$ و $-1$ دلار "
            "را با @eq-ch13-jump حساب کنید. (ب) دوره پایدار پله $+0.2$ دلار را "
            "با تقریب واکنش‌پذیری کوچک و $\\sum\\beta_i/\\lambda_i=0.09186\\ "
            "\\mathrm{s}$ برآورد کنید و بگویید چرا با دوره دقیق فرق دارد. (پ) "
            "پس از پله $-1$ دلار، چرا دوره کاهش توان سرانجام نزدیک "
            "$-79\\ \\mathrm{s}$ می‌شود، و با پله منفی بزرگ‌تر هم قدر مطلق آن "
            "کوتاه‌تر از این نمی‌شود؟")
    T_small = (k.Lam + sum(b / l for b, l in zip(k.beta_i, k.lam))) / (0.2 * k.beta)
    ans = ("(الف) " + mq(rows[0][1], ".4f") + " و " + mq(rows[1][1], ".4f")
           + ". (ب) " + mq(T_small, ".1f", SEC) + "؛ دوره دقیق "
           + mq(1 / rows[0][2], ".2f", SEC) + ". با وارون دوره "
           + mq(rows[0][2], ".4f", r"\mathrm{s^{-1}}") + "، شرط $s\\ll\\lambda_i$ "
           "برای دو گروه کند برقرار نیست. (پ) ریشه‌ای که در پایان می‌ماند "
           "نزدیک $-\\lambda_1=-0.0127\\ \\mathrm{s^{-1}}$ است؛ پیش‌سازهای گروه "
           "اول بلندترین نیمه‌عمر را دارند، پس در پایان توان با همان آهنگی کم "
           "می‌شود که آن‌ها واپاشی می‌کنند.")
    return Exercise(1, text, ans)


def ex_doppler():
    a, b = model.sqrtT_fit(data.reg("hrr_safety13.anl_fuel_temp_leu")["T_C"],
                           data.reg("hrr_safety13.anl_fuel_temp_leu")["drho_1000"])
    b_pcm = b * 100.0                                 # mk -> pcm
    T1, T2 = 100 + 273.15, 300 + 273.15
    d = b_pcm * (math.sqrt(T2) - math.sqrt(T1))
    text = ("با قانون $\\sqrt T$ (@eq-ch13-doppler-sqrt) و ضریب $b$ برازش‌شده به "
            "جدول ۶ محک، (الف) ضریب محلی دوپلر را در $100$ و $300$ درجه "
            "بدهید؛ (ب) حساب کنید گرم شدن سوخت از $100$ به $300$ درجه "
            "واکنش‌پذیری را چقدر کاهش می‌دهد، و با ضرب ضریب $38$ تا $50$ درجه "
            "($-2.58\\ \\mathrm{pcm/K}$) در $200$ درجه مقایسه کنید. (پ) بیرون از "
            "بازه برازش ($20$ تا $200$ درجه) به این عدد چقدر می‌توان اعتماد کرد؟")
    ans = ("$b=" + num(b_pcm, ".2f") + r"\ \mathrm{pcm}/\sqrt{\mathrm K}$. (الف) "
           + mq(b_pcm / (2 * math.sqrt(T1)), ".3f", PCMK) + " و "
           + mq(b_pcm / (2 * math.sqrt(T2)), ".3f", PCMK) + ". (ب) "
           + mq(d, ".1f", PCM) + " در برابر " + mq(-2.58 * 200, ".0f", PCM)
           + "؛ ضریب ثابت " + mq((-516 / d - 1) * 100, ".0f") + " درصد بیشتر "
           "می‌دهد. (پ) فقط به‌عنوان برآورد؛ بالای $200$ درجه برازش آزموده "
           "نشده است.")
    return Exercise(2, text, ans)


def ex_void():
    t = data.reg("hrr_safety13.anl_water_density_leu")
    i = t["rho_gcm3"].index(0.975)
    fv = (0.993 - 0.975) / 0.993
    drho = t["drho_1000"][i] * 1e-3
    fb = feedback()
    aiso = fb.af + fb.ac
    text = ("در جدول ۵ محک، چگالی $0.975\\ \\mathrm{g/cm^3}$ نسبت به $0.993$ "
            "تغییر واکنش‌پذیری " + mq(t["drho_1000"][i] * 100, ".1f", PCM)
            + " دارد. (الف) کسر تهی هم‌ارز و ضریب تهی‌شدگی میانگین را به [pcm]{.ltr} و "
            "دلار بر درصد بدهید. (ب) چند درجه گرم شدن یکنواخت قلب، با ضریب دمای هم‌دمای "
            + mq(aiso * 1e5, ".2f", PCMK) + "، همین اثر را دارد؟ (پ) چرا قدر مطلق "
            "ضریب تهی‌شدگی با زیاد شدن کسر تهی زیاد می‌شود؟")
    ans = ("(الف) $f_V=" + num(fv * 100, ".2f") + r"\ \%$؛ "
           + mq(drho * 1e5 / (fv * 100), ".1f", r"\mathrm{pcm}/\%") + "، یعنی "
           + mq(drho / dollar() / (fv * 100), ".4f") + " دلار بر درصد. (ب) "
           + mq(drho / aiso, ".1f", r"\mathrm{K}") + ". (پ) چون با کم شدن "
           "چگالی آب، مساحت مهاجرت و همراه آن نشت تندتر از خطی زیاد می‌شود؛ قلب "
           "کم‌آب‌تر به هر درصد تهی اضافی حساس‌تر است.")
    return Exercise(2, text, ans)


def ex_power():
    th, fb = thermal(), feedback()
    aP = model.power_defect(1e6, th, fb) / 1e6
    P1 = 10e6 - 0.05 * kin().beta / aP
    th2 = model.replace(th, Wcp=th.Wcp * 0.8, hA=th.hA * 0.8 ** th.h_exp)
    aP2 = model.power_defect(1e6, th2, fb) / 1e6
    text = ("با مدل دوگره (درس @sec-ch13-d-power)، (الف) توان نهایی پس از "
            "پله $+0.05$ دلار در $10\\ \\mathrm{MW}$ را با قضیه حالت نهایی حساب "
            "کنید. (ب) اگر دبی $20$ درصد کم شود (مقدار فرضی آموزشی؛ $hA$ با "
            "دبی به نمای $0.8$ متناسب است)، ضریب توان چقدر می‌شود؟ (پ) چرا قدر مطلق "
            "ضریب توان با کم شدن دبی زیاد می‌شود، با این‌که ضریب‌های دما ثابت‌اند؟")
    ans = ("ضریب توان " + mq(aP * 1e11, ".3f", r"\mathrm{pcm/MW}") + ". (الف) "
           + mq(P1 / 1e6, ".3f", MW) + ". (ب) " + mq(aP2 * 1e11, ".3f",
                                                      r"\mathrm{pcm/MW}")
           + "، " + mq(aP2 / aP, ".3f") + " برابر. (پ) با دبی کمتر، هر مگاوات آب و "
           "سوخت را بیشتر گرم می‌کند، و ضریب توان جمع حاصل‌ضرب هر ضریب دما در "
           "افزایش دمای آن گره به ازای هر مگاوات است.")
    return Exercise(2, text, ans)


def ex_lump():
    th = thermal()
    tau = th.Cf / th.hA
    t95 = -tau * math.log(0.05)
    text = ("گره سوخت قلب محک را با $C_f$ و $hA$ درس @sec-ch13-d-lump در نظر بگیرید. (الف) ثابت "
            "زمانی و زمان رسیدن به $95$ درصد تغییر نهایی دما پس از یک پله توان را، "
            "با دمای آب ثابت، حساب کنید. (ب) نوسانی سینوسی از توان با بسامد $10\\ \\mathrm{Hz}$ "
            "داریم. دامنه نوسان دمای سوخت چه کسری از دامنه آن در نوسان بسیار کند است؟ "
            "(راهنما: @eq-ch13-lag.)")
    w = 2 * math.pi * 10
    ans = ("(الف) $\\tau_f=" + num(tau, ".4f") + r"\ \mathrm{s}$؛ "
           "$t_{95}=3\\tau_f=" + num(t95, ".3f") + r"\ \mathrm{s}$. (ب) "
           "$1/\\sqrt{1+(\\omega\\tau)^2}=" + num(1 / math.sqrt(1 + (w * tau) ** 2), ".3f")
           + "$ با $\\omega\\tau=" + num(w * tau, ".2f") + "$؛ دمای سوخت "
           "نوسان‌های تند توان را با دامنه کوچک‌تری دنبال می‌کند. در حل دو گره با هم، "
           "آب هم گرم می‌شود و رسیدن به $95$ درصد حدود نیم ثانیه طول می‌کشد "
           "(@sec-ch13-e-limits).")
    return Exercise(2, text, ans)


def ex_zpt():
    k = kin()
    out = []
    for f in (0.001, 1.0, 100.0):
        g = model.G0(2j * math.pi * f, k) * k.beta
        g1 = model.G0_one_group(2j * math.pi * f, k.beta,
                                k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam)),
                                k.Lam) * k.beta
        out.append((f, abs(g), abs(g1), math.degrees(np.angle(g))))
    text = ("تابع تبدیل توان صفر قلب محک (@eq-ch13-zpt) را در نظر بگیرید. (الف) $|G_0|\\beta$ و فاز را "
            "در $0.001$، $1$ و $100\\ \\mathrm{Hz}$ با شکل یک‌گروهی "
            "(@eq-ch13-zpt-one، $\\bar\\lambda=0.0792\\ \\mathrm{s^{-1}}$) با دست "
            "حساب و با شش‌گروهی مقایسه کنید. (ب) نوسان‌سازی که واکنش‌پذیری را با "
            "دامنه $1$ سنت در $1\\ \\mathrm{Hz}$ تغییر می‌دهد، چه دامنه نسبی در توان "
            "می‌سازد؟")
    rows = "؛ ".join(f"${f:g}\\ \\mathrm{{Hz}}$: شش‌گروهی {mq(a, '.3f')}، "
                    f"یک‌گروهی {mq(b, '.3f')}، فاز مدل شش‌گروهی {mq(p, '.1f')} درجه"
                    for f, a, b, p in out)
    ans = ("(الف) " + rows + ". (ب) $0.01\\times" + num(out[1][1], ".3f") + "="
           + num(0.01 * out[1][1], ".4f") + "$، یعنی حدود یک درصد.")
    return Exercise(2, text, ans)


def ex_poles():
    k, fb = kin(), feedback()
    th = thermal(nodes=1)
    lam = k.beta / sum(b / l for b, l in zip(k.beta_i, k.lam))
    C, K, a = th.Cf + th.Cc, 2 * th.Wcp, fb.af + fb.ac
    P0 = 3e6
    A, B, Cc = k.beta * C, k.beta * K - a * P0, -a * P0 * lam
    d = math.sqrt(B * B - 4 * A * Cc)
    r1, r2 = (-B + d) / (2 * A), (-B - d) / (2 * A)
    text = ("با معادله مشخصه درجه دو (@eq-ch13-char2) و داده‌های درس @sec-ch13-g-poles، قطب‌های "
            "قلب محک را در توان $3\\ \\mathrm{MW}$ (مقدار فرضی آموزشی) با دست "
            "حساب کنید. ثابت زمانی قطب کند چقدر است؟ چرا با کم شدن توان این "
            "ثابت زمانی بلندتر می‌شود؟")
    ans = ("$s_1=" + num(r1, ".3e") + r"\ \mathrm{s^{-1}}$ و $s_2=" + num(r2, ".3f")
           + r"\ \mathrm{s^{-1}}$؛ ثابت زمانی کند " + mq(-1 / r1, ".0f", SEC)
           + ". بهره پسخوراند با $P_0$ متناسب است؛ در توان کمتر، پسخوراند ضعیف‌تر "
           "و رسیدن به حالت نهایی کندتر است.")
    return Exercise(3, text, ans)


def ex_nf():
    k = kin()
    th, fb = thermal(), feedback()
    gD = abs(fb.af) / th.Cf
    out = []
    for rd in (1.25, 1.75):
        s0 = (rd - 1) * k.beta / k.Lam
        nf = model.nordheim_fuchs(s0, k.Lam, gD)
        out.append((rd, s0, nf))
    text = ("با الگوی نوردهایم–فوکس و $\\gamma_D$ (@eq-ch13-gamma)، برای پله‌های "
            "$1.25$ و $1.75$ دلار از یک وات (مقدار فرضی آموزشی) وارون دوره آنی، انرژی کل، "
            "توان بیشینه و پهنای قله در نیمه بیشینه را حساب کنید. نسبت توان‌های بیشینه را با "
            "قانون مربع بسنجید. برای کدام پله فرض بی‌دررو بهتر است؟")
    parts = []
    for rd, s0, nf in out:
        parts.append(f"${rd:g}$ دلار: $s_0={num(s0, '.2f')}" + r"\ \mathrm{s^{-1}}$، "
                     + mq(nf["E_tot"] / 1e6, ".2f", MJ) + "، "
                     + mq(nf["P_max"] / 1e6, ".1f", MW) + "، "
                     + mq(nf["fwhm"] * 1e3, ".1f", MS))
    ans = ("؛ ".join(parts) + ". نسبت توان‌ها " + mq(out[1][2]["P_max"] / out[0][2]["P_max"], ".2f")
           + " $=(0.75/0.25)^2=9$. برای $1.75$ دلار، که پهنایش از ثابت زمانی سوخت "
           "($84\\ \\mathrm{ms}$) بسیار کوتاه‌تر است.")
    return Exercise(3, text, ans)


def ex_xenon():
    big = data.reg("ch13.xenon_cases")
    R, H = 150.0, 150.0 * big["large_core_H_cm"] / big["large_core_R_cm"]
    sp = model.bare_separation(R, H, big["large_core_M2_cm2"], big["large_core_kinf"])
    text = ("یک قلب برهنه آموزشی با $R=150\\ \\mathrm{cm}$، $M^2=60\\ \\mathrm{cm^2}$ و "
            "$k_\\infty=1.25$ در نظر بگیرید (مقدارهای فرضی آموزشی). نسبت ارتفاع به "
            "شعاع آن همان نسبت در مثال @exm-ch13-xenon است. (الف) فاصله مُد محوری و زاویه‌ای را با "
            "@eq-ch13-sep حساب کنید. (ب) با مرز $d_\\mathrm{crit}=0.0137$ (شار "
            "$3\\times10^{13}\\ \\mathrm{cm^{-2}s^{-1}}$)، کج‌شدن شار در این قلب، بدون "
            "پسخوراند توان، رشد می‌کند یا از بین می‌رود؟")
    ans = ("$H=" + num(H, ".1f") + r"\ \mathrm{cm}$. (الف) $d_\mathrm{ax}=" + num(sp["d_ax"], ".5f")
           + "$، $d_\\mathrm{az}=" + num(sp["d_az"], ".5f") + "$. (ب) کوچک‌ترین فاصله "
           + mq(sp["d_min"], ".5f") + (" از مرز بزرگ‌تر است، پس کج‌شدن شار از بین می‌رود."
                                        if sp["d_min"] > 0.0137 else
                                        " از مرز کوچک‌تر است، پس کج‌شدن شار در این قلب رشد می‌کند."))
    return Exercise(3, text, ans)


def ex_spert():
    r = data.reg("spert13.d1225_runs")
    a = np.array(r["alpha0"])
    P = np.array(r["p_peak_MW"])
    m = (a >= 20) & (a <= 150)
    c, n = model.power_law_fit(a[m], P[m])
    text = ("با داده‌های [SPERT I D-12/25]{.ltr} (پیوست @sec-app-d)، قانون توانی "
            "$P_\\mathrm{max}=c\\,s_0^n$ را فقط روی پله‌های $20\\le s_0\\le150\\ "
            "\\mathrm{s^{-1}}$ برازش کنید (کادر درس @sec-ch13-i-spert). نما با "
            "برازش کل بازه ($1.69$) چه فرقی دارد و این درباره ثابت بودن نما چه "
            "می‌گوید؟")
    ans = ("با $" + str(int(m.sum())) + "$ پله: $n=" + num(n, ".3f") + "$ و $c="
           + num(c, ".4f") + r"\ \mathrm{MW}$. اختلاف نما با برازش کل بازه کوچک است "
           "اما صفر نیست؛ نما در بازه‌های مختلف کمی فرق می‌کند و قانون توانی "
           "فقط خلاصه‌ای از داده‌هاست، نه قانونی برای همه بازه‌ها.")
    return Exercise(3, text, ans)


def ex_stiff():
    k = kin()
    text = ("می‌خواهید دستگاه جفت‌شده این فصل را با روش اویلر صریح و گام ثابت حل "
            "کنید. (الف) بیشترین گام پایدار را برای قلب در حالت پایا و پس از پله "
            "$+0.5$ دلار با @eq-ch13-explicit-limit حساب کنید. (ب) برای شبیه‌سازی "
            "$600\\ \\mathrm{s}$، تعداد گام‌ها چقدر است؟ (پ) چرا روش ضمنی با گام "
            "$0.1\\ \\mathrm{s}$ در عمل بهتر است، با این‌که هر گامش گران‌تر است؟")
    h0 = 2 * k.Lam / k.beta
    h1 = 2 * k.Lam / (0.5 * k.beta)
    ans = ("(الف) " + mq(h0 * 1e3, ".2f", MS) + " و " + mq(h1 * 1e3, ".2f", MS)
           + ". (ب) حدود " + mq(600 / h0, ".3g") + " گام. (پ) با $6000$ گام و چند "
           "تکرار نیوتن در هر گام، کار ده‌ها بار کمتر است؛ دقت را مُدهای کند تعیین "
           "می‌کنند، نه مُد آنی.")
    return Exercise(3, text, ans)


def ex_basis():
    paret = data.reg("hrr_safety13.paret_coeff_leu")
    D = dollar()
    text = ("یک گزارش ضریب دمای آب در چگالی ثابت را $-1.082\\times10^{-2}$ دلار بر درجه "
            "و ضریب تهی‌شدگی را $-0.4047$ دلار بر درصد آورده است، بی‌آن‌که بازه را بگوید "
            "(پیوست @sec-app-d). (الف) این دو را به [pcm]{.ltr} برگردانید. (ب) با "
            "مثال @exm-ch13-basis بگویید هر کدام با کدام بازه جدول‌های [ANL]{.ltr} "
            "سازگار است. (پ) اگر کسی به‌جای آن، ضریب دمای آب در چگالی ثابت را از بازه $38$ تا "
            "$50$ درجه بردارد، در یک گرم شدن $30$ درجه‌ای چقدر اختلاف می‌سازد؟")
    c_pcm = -abs(paret["coolant_temp_dollar_per_C"]) * D * 1e5
    v_pcm = -abs(paret["void_dollar_per_pct"]) * D * 1e5
    ans = ("(الف) " + mq(c_pcm, ".3f", PCMK) + " و " + mq(v_pcm, ".1f", r"\mathrm{pcm}/\%")
           + ". (ب) دمای آب با میانگین $38$ تا $100$ درجه و تهی‌شدگی با $0.993$ تا "
           "$0.988\\ \\mathrm{g/cm^3}$. (پ) $(-8.067+" + num(-c_pcm, ".3f") + ")\\times30="
           + num((-8.067 - c_pcm) * 30, ".1f") + r"\ \mathrm{pcm}$؛ قدر مطلق آن کمتر از یک سنت است.")
    return Exercise(4, text, ans)


def ex_design_target():
    text = ("**طراحی باز.** گروه تولید پردیس می‌خواهد یک هدف تابش با ارزش حدود "
            "$-0.05$ دلار (مقدار فرضی آموزشی) را در تله شار وارد و خارج کند. با "
            "ابزارهای این فصل، یک یادداشت فنی یک‌صفحه‌ای بنویسید که بگوید (۱) اگر "
            "هیچ جبرانی نباشد، توان رآکتوری که در ده مگاوات کار می‌کند به چه مقداری و "
            "در چه مدتی می‌رسد؛ (۲) "
            "سرعت ورود یا خروج هدف چه اثری بر شکل پاسخ دارد (آن را با ردگیری "
            "شبه‌ایستا مقایسه کنید)؛ (۳) کدام ورودی‌ها (ضریب‌ها، مدل گرمایی، ارزش "
            "هدف) بیشترین عدم قطعیت را دارند؛ و (۴) چه پرسش‌هایی را باید به "
            "فصل‌های کنترل و تحلیل ایمنی سپرد. هیچ حد یا دستوری پیشنهاد نکنید.")
    th, fb = thermal(), feedback()
    aP = model.power_defect(1e6, th, fb) / 1e6
    dP = 0.05 * dollar() / abs(aP) / 1e6
    ans = ("معیارهای پاسخ کامل: (۱) با قضیه حالت نهایی جابه‌جایی حدود "
           + mq(dP, ".2f", MW) + " (مدل دوگره) و ثابت زمانی حدود یک دقیقه "
           "(@eq-ch13-approach)، پس چند دقیقه تا نزدیکی توان نهایی؛ (۲) خروج در چند ثانیه برای نزدیک شدن کند "
           "هنوز مانند پله است ($\\tau$ حدود $57$ تا $81$ ثانیه) و فقط جهش آنی "
           "را در همان چند ثانیه پخش می‌کند، چون $\\Lambda/\\beta=6$ میلی‌ثانیه "
           "بسیار کوتاه‌تر است؛ ردگیری شبه‌ایستا (درس @sec-ch13-e-limits) وقتی "
           "درست است که خروج چند دقیقه، بسیار بلندتر از $\\tau$، طول بکشد؛ "
           "(۳) ارزش هدف (فصل @sec-ch11) و ضریب توان (به‌ویژه ضریب انتقال گرما) "
           "بیشترین اثر را دارند؛ (۴) جبران با سامانه کنترل (فصل @sec-ch15) و "
           "تحلیل گذرا با برنامه صحه‌گذاری‌شده (فصل @sec-ch37). پاسخ نباید حد، "
           "تنظیم یا دستور کاری بدهد.")
    return Exercise(5, text, ans, design=True)


def ex_design_fuel():
    text = ("**طراحی باز.** فرض کنید گزینه‌ای برای سوختی با همان $\\beta$ و "
            "$\\Lambda$ اما ضریب دوپلر دو برابر و ظرفیت گرمایی مغز $20$ درصد بیشتر "
            "(مقدارهای فرضی آموزشی) پیشنهاد شده است. با ابزارهای فصل، بدون ادعای "
            "ایمنی، مقایسه کنید: (۱) ضریب توان و کسری توان؛ (۲) توان بیشینه "
            "الگوی نوردهایم–فوکس برای پله $1.5$ دلار؛ (۳) پایداری خطی؛ و (۴) بگویید "
            "کدام نتیجه‌ها به مدل تک‌فاز حساس‌اند و برای تصمیم واقعی چه تحلیل‌هایی "
            "لازم است.")
    k = kin()
    th, fb = thermal(), feedback()
    th2 = model.replace(th, Cf=th.Cf + 0.2 * thermal_parts_meat())
    fb2 = model.Feedback(2 * fb.af, fb.ac)
    a1 = model.power_defect(1e6, th, fb) / 1e6
    a2 = model.power_defect(1e6, th2, fb2) / 1e6
    s0 = 0.5 * k.beta / k.Lam
    g1, g2 = abs(fb.af) / th.Cf, abs(fb2.af) / th2.Cf
    P1 = model.nordheim_fuchs(s0, k.Lam, g1)["P_max"]
    P2 = model.nordheim_fuchs(s0, k.Lam, g2)["P_max"]
    ans = ("معیارهای پاسخ کامل: (۱) ضریب توان از " + mq(a1 * 1e11, ".2f", r"\mathrm{pcm/MW}")
           + " به " + mq(a2 * 1e11, ".2f", r"\mathrm{pcm/MW}") + " (فقط سهم دوپلر دو برابر "
           "می‌شود؛ ظرفیت گرمایی دماهای پایا را عوض نمی‌کند)؛ (۲) ضریب پسخوراند "
           "انرژی با سهم سوخت به‌تنهایی، $\\gamma_D$، از " + mq(g1, ".3e", r"\mathrm{J^{-1}}") + " به "
           + mq(g2, ".3e", r"\mathrm{J^{-1}}") + " و توان بیشینه از "
           + mq(P1 / 1e6, ".0f", MW) + " به " + mq(P2 / 1e6, ".0f", MW)
           + "؛ (۳) با ضریب‌های منفی، مدل خطی در هر توان پایدار می‌ماند؛ (۴) "
           "جوشش، توزیع فضایی و رفتار ماده سوخت بیرون از مدل‌اند و تحلیل صحه‌گذاری‌شده "
           "و داده‌های تأییدشده سوخت لازم است (فصل‌های @sec-ch24 و @sec-ch37).")
    return Exercise(5, text, ans, design=True)


def thermal_parts_meat():
    import common
    return common.thermal_parts()["C_meat"]


def ex_conceptual():
    text = ("**پرسش مفهومی.** درست یا نادرست؟ هر کدام را در دو جمله با فیزیک "
            "فصل توضیح دهید: (الف) «پسخوراند منفی توان را به مقدار پیش از پله "
            "برمی‌گرداند.» (ب) «اگر ضریب توان منفی باشد، رآکتور در هر حالتی "
            "پایدار است.» (پ) «انرژی یک گذرای خودمحدود به زمان نسل بستگی دارد.» "
            "(ت) «نوسان فضایی زنون توان کل را نوسانی می‌کند.»")
    ans = ("(الف) نادرست؛ پسخوراند مقدار از پیش تعیین‌شده‌ای ندارد و توان در مقداری ثابت می‌شود که در آن "
           "پسخوراند پله را جبران کند (@eq-ch13-final). (ب) نادرست؛ پسخوراند مثبت تند "
           "در کنار پسخوراند منفی کند می‌تواند ناپایداری نوسانی بسازد (درس @sec-ch13-g-margins). (پ) "
           "نادرست؛ $E_\\mathrm{tot}=2(\\rho_0-\\beta)/\\gamma$، و $\\Lambda$ فقط توان "
           "بیشینه و پهنا را تعیین می‌کند. (ت) نادرست؛ فقط توزیع توان جابه‌جا می‌شود.")
    return Exercise(1, text, ans)


def build():
    return [ex_drho(), ex_jump(), ex_conceptual(),
            ex_doppler(), ex_void(), ex_power(), ex_lump(), ex_zpt(),
            ex_poles(), ex_nf(), ex_xenon(), ex_spert(),
            ex_basis(), ex_design_target(), ex_design_fuel()]


if __name__ == "__main__":
    ex = build()
    write(13, "دینامیک رآکتور، پسخوراند واکنش‌پذیری و پایداری",
          "پانزده تمرین، از ساختن یک ضریب از جدول تا نوشتن یک یادداشت فنی. "
          "سطح‌های ۱ و ۲ با کاغذ و ماشین‌حساب حل می‌شوند. از سطح ۳ به بعد "
          "برنامه `model.py` فصل کمکتان می‌کند. دو تمرین «طراحی باز» یک پاسخ "
          "درست ندارند؛ معیار پاسخ خوب در پیوست @sec-app-g آمده است، کنار "
          "پاسخ بقیه. همه عددها نتیجه آموزشی‌اند، نه مقدار طراحی.",
          ex, [])
