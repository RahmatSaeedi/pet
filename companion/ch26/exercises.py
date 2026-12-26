"""Chapter 26 exercises and answers (D-006). Every answer number is computed.

Inputs are data values, the chapter's model functions, or illustrative values stated in
the exercise text. The answers of the self-checks live in the chapter summary.

    python companion/ch26/exercises.py
"""
from __future__ import annotations

import csv
import math
import os

import numpy as np

import l_depression as dep
import l_resonance as res
import l_thermal
from common import (COMP, F_TRAP, NA, atomic_weight, ch10_sigma_eff, density, model as m, n_density, return_number,
                    sigma, t26)
from homayoun.exercises import Exercise, write

AU_N = density("Au") * NA / atomic_weight("Au")          # data values, not retyped literals
SA_AU = AU_N * sigma("Au-197", "sigma_a") * 1e-24
Q0_AU = sigma("Au-197", "I_g") / sigma("Au-197", "sigma_g")
CACHE: dict = {}
PUZZLE = os.path.join(os.path.dirname(COMP), "diagrams", "data", "ch26-puzzle.csv")


def num(x, spec=".4g"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4g", unit=""):
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


def foil(um: float, pos: str = "trap") -> dict:
    v = l_thermal.bodies()[f"Au foil {um:.0f} um"]
    q = res.body_rates(v, pos, CACHE)
    return dict(lo=q["th_shd"] / q["th_thin"], hi=q["ep_shd"] / q["ep_thin"],
                s=q["ep_thin"] / (q["th_thin"] + q["ep_thin"]),
                r_thin=(q["th_thin"] + q["ep_thin"]) / q["ep_thin"])


def ex_chord():
    r = 0.05
    h = 0.1
    fin = 4 * math.pi * r ** 2 * h / (2 * math.pi * r * h + 2 * math.pi * r ** 2)
    text = (r"طول میانگین وتر $\bar l=4V/S$ را برای یک کره و یک استوانه بلند، هر دو با شعاع $0.5\ \mathrm{mm}$، "
            r"حساب کنید. بعد استوانه را کوتاه کنید: طول $1\ \mathrm{mm}$، و این بار دو قاعده را هم در $S$ بیاورید. "
            "طول میانگین وتر چه می‌شود؟ (درس @sec-ch26-d-picture)")
    ans = ("کره: $4R/3=" + num(m.mean_chord("sphere", r) * 10, ".3f") + r"\ \mathrm{mm}$. استوانه بلند: $2R="
           + num(20 * r, ".3f") + r"\ \mathrm{mm}$. استوانه کوتاه: $V=\pi R^2h$ و $S=2\pi Rh+2\pi R^2$، پس "
           + r"$\bar l=2Rh/(h+R)=" + num(10 * fin, ".3f") + r"\ \mathrm{mm}$. کوتاه‌تر است، چون نوترون از دو قاعده هم وارد "
           "و خارج می‌شود. با وتر کوتاه‌تر، خودحفاظی همان ماده کمتر است.")
    return Exercise(1, text, ans)


def ex_foil():
    t = 50e-4
    tau = SA_AU * t
    g = m.g_from_xs("slab", t, SA_AU)
    approx = 1 / (1 + 2 * tau)
    text = (r"ورقه طلایی با ضخامت $50\ \mathrm{\mu m}$ در شار حرارتی همسانگرد است و $\Sigma_\mathrm a=" + num(SA_AU, ".3f")
            + r"\ \mathrm{cm^{-1}}$. ضخامت نوری $\tau$ و ضریب خودحفاظی $G$ را با @eq-ch26-slab و با "
            r"$E_3(" + num(tau, ".5f") + ")=" + num((1 - float(m.p_slab(tau))) / 2, ".5f")
            + "$ حساب کنید. تقریب گویا، @eq-ch26-wigner، چه می‌دهد؟")
    ans = (r"$\tau=" + num(tau, ".5f") + "$ و $G=" + num(g, ".4f") + r"$. تقریب گویا با $x=2\tau$ مقدار $"
           + num(approx, ".4f") + "$ می‌دهد، $" + num(100 * abs(approx / g - 1), ".1f")
           + "$ درصد " + ("بیشتر" if approx > g else "کمتر") + " (پایه: $G$ دقیق). برای ورقه بسیار نازک تقریب گویا کمی زیاد می‌دهد؛ "
           "برای سیم و کره، و برای ورقه ضخیم‌تر، کم می‌دهد.")
    return Exercise(1, text, ans)


def ex_wire():
    g = m.g_from_xs("cyl", 0.025, SA_AU)
    gf = m.g_from_xs("slab", 100e-4, SA_AU)
    text = (r"یک سیم طلا با شعاع $0.25\ \mathrm{mm}$ و یک ورقه طلا با ضخامت $100\ \mathrm{\mu m}$ داریم. بدون حساب $G$، "
            r"فقط با $x=\Sigma_\mathrm a\bar l$، بگویید کدام ضریب خودحفاظی کوچک‌تری دارد. بعد با تقریب گویا هر دو را حساب کنید.")
    ans = (r"سیم: $\bar l=0.050\ \mathrm{cm}$ و $x=" + num(SA_AU * 0.05, ".3f") + r"$. ورقه: $\bar l=0.020\ \mathrm{cm}$ و $x="
           + num(SA_AU * 0.02, ".3f") + "$. سیم وتر بلندتری دارد، پس $G$ آن کوچک‌تر است. تقریب گویا: $"
           + num(1 / (1 + SA_AU * 0.05), ".3f") + "$ و $" + num(1 / (1 + SA_AU * 0.02), ".3f") + "$. مقدار دقیق: $"
           + num(g, ".3f") + "$ و $" + num(gf, ".3f") + "$.")
    return Exercise(1, text, ans)


def ex_sigmab():
    out = []
    st = 3.044e4
    for t in (25e-4, 100e-4):
        sb = 1 / (AU_N * 2 * t) * 1e24
        out.append((sb, sb / (st + sb)))
    text = (r"سطح مقطع گریز $\sigma_\mathrm b=1/(N\bar l)$ را برای ورقه‌های طلای $25$ و $100$ میکرومتری حساب کنید. "
            r"در قله تشدید $4.9$ الکترون‌ولت $\sigma_\mathrm t=3.044\times10^{4}\ \mathrm b$ است. وزن "
            r"$\sigma_\mathrm b/(\sigma_\mathrm t+\sigma_\mathrm b)$ در قله برای هر ورقه چقدر است؟ (درس @sec-ch26-e-lump)")
    ans = (r"$\sigma_\mathrm b=" + num(out[0][0], ".0f") + "$ و $" + num(out[1][0], ".0f")
           + r"\ \mathrm b$. وزن در قله $" + num(out[0][1], ".3f") + "$ و $" + num(out[1][1], ".3f")
           + "$ است. در ورقه ضخیم‌تر، شار درون ورقه در انرژی قله به چند درصد شار بیرون می‌رسد.")
    return Exercise(2, text, ans)


def ex_gtot():
    q = foil(25)
    s2 = foil(25, "in-core")["s"]                       # the share of the lump integral, as in tbl-ch26-e-forms
    a = (1 - q["s"]) * q["lo"] + q["s"] * q["hi"]
    b = (1 - s2) * q["lo"] + s2 * q["hi"]
    text = (r"برای ورقه طلای $25$ میکرومتری، ضریب خودحفاظی زیر مرز کادمیم $" + num(q["lo"], ".4f") + "$ و بالای آن $"
            + num(q["hi"], ".4f") + r"$ است. ضریب کل را در تله شار با $s_\mathrm{epi}=" + num(q["s"], ".3f")
            + "$ و در قلب با $" + num(s2, ".3f") + "$ حساب کنید (@eq-ch26-gtot). چرا یک ورقه دو ضریب دارد؟")
    ans = ("تله شار: $" + num(a, ".3f") + "$؛ قلب: $" + num(b, ".3f") + "$، $" + num(100 * (1 - b / a), ".0f")
           + "$ درصد کمتر (پایه: تله شار). ورقه همان است. طیف عوض شده است: در قلب سهم بیشتری از گیراندازی در تشدیدهاست، "
           "و خودحفاظی تشدیدها بزرگ‌تر است.")
    return Exercise(2, text, ans)


def ex_rcd():
    q = foil(100)
    ratio = q["lo"] / q["hi"]
    r = 1 + ratio * (q["r_thin"] - 1)
    f_thin, f_foil = (q["r_thin"] - 1) * Q0_AU, (r - 1) * Q0_AU
    text = (r"برای ورقه طلای $100$ میکرومتری، نسبت دو ضریب خودحفاظی، زیر به بالای مرز کادمیم، $" + num(ratio, ".3f")
            + r"$ است، و یک لایه بسیار نازک طلا در تله شار $R_\mathrm{Cd}=" + num(q["r_thin"], ".3f")
            + r"$ می‌داد. $R_\mathrm{Cd}$ این ورقه را پیدا کنید. اگر کسی $f=(R_\mathrm{Cd}-1)Q_0$ را با $Q_0="
            + num(Q0_AU, ".2f") + "$ و بدون تصحیح خودحفاظی به کار ببرد، چه مقداری برای $f$ به دست می‌آورد؟")
    ans = (r"$R_\mathrm{Cd}=" + num(r, ".2f") + "$ (@eq-ch26-rcd-foil) و $f=" + num(f_foil, ".0f") + "$. همان رابطه برای لایه نازک $"
           + num(f_thin, ".1f") + "$ می‌دهد. مقدار ورودی طیف $" + num(F_TRAP, ".0f") + "$ است؛ فاصله کوچک باقی‌مانده از "
           "شکل طیف در مرز کادمیم است. چون خودحفاظی تشدیدی تصحیح نشده، $f$ حدود $" + num(f_foil / f_thin, ".1f")
           + "$ برابر مقدار لایه نازک خوانده شده است.")
    return Exercise(2, text, ans)


def ex_return():
    r = return_number(0.05)
    f = [1 / (1 + p * r) for p in (0.1, 0.5, 1.0)]
    text = (r"یک سیم با شعاع $0.5\ \mathrm{mm}$ در آب است و عدد بازگشت آن $r=" + num(r, ".3f")
            + r"$ است. $F_\mathrm{inc}$ را برای احتمال جذب $P=0.1$، $0.5$ و $1$ حساب کنید (@eq-ch26-finc). "
            r"احتمال بازگشت $w$ چقدر است؟ چرا $F_\mathrm{inc}$ هرگز از یک بزرگ‌تر نمی‌شود؟")
    ans = (r"$F_\mathrm{inc}=" + num(f[0], ".3f") + "$، $" + num(f[1], ".3f") + "$ و $" + num(f[2], ".3f")
           + "$. $w=r/(1+r)=" + num(r / (1 + r), ".3f") + r"$: از هر صد نوترونی که سیم را ترک می‌کند حدود $"
           + num(100 * r / (1 + r), ".0f") + r"$ تا به آن برمی‌گردد. $P$ و $r$ هر دو نامنفی‌اند، پس مخرج از یک کوچک‌تر نمی‌شود. "
           "از نظر فیزیکی، هدف چشمه نوترون نیست و فقط می‌تواند از نوترون‌های بازگشتی کم کند.")
    return Exercise(3, text, ans)


def ex_dep():
    rows = []
    for r in (0.02, 0.05, 0.3, 1.0):
        rows.append((r, m.return_number_diffusion(r, dep.D2, dep.L2), return_number(r)))
    text = (r"عدد بازگشت را با نظریه پخش، $r=LK_0(R/L)/(4DK_1(R/L))-\tfrac12$، برای $R=0.3$ و $1.0\ \mathrm{cm}$ در آب حساب کنید: "
            r"$L=" + num(dep.L2, ".3f") + r"\ \mathrm{cm}$ و $D=" + num(dep.D2, ".5f") + r"\ \mathrm{cm}$. بعد همان را برای "
            r"$R=0.02\ \mathrm{cm}$ حساب کنید و بگویید چرا جواب پذیرفتنی نیست.")
    ans = ("پخش: $" + num(rows[2][1], ".3f") + "$ و $" + num(rows[3][1], ".3f") + "$؛ مونت‌کارلو $" + num(rows[2][2], ".3f")
           + "$ و $" + num(rows[3][2], ".3f") + r"$. برای $0.02\ \mathrm{cm}$ پخش $" + num(rows[0][1], ".3f")
           + r"$ می‌دهد. شمار بازگشت‌ها نمی‌تواند منفی باشد. شعاع سیم از پویش آزاد ترابرد آب، $" + num(3 * dep.D2, ".2f")
           + r"\ \mathrm{cm}$، بسیار کوچک‌تر است و شیب شار در این فاصله با قانون فیک تعیین نمی‌شود.")
    return Exercise(3, text, ans)


def ex_dilute():
    n_co = n_density(density("Co"), atomic_weight("Co"))
    sa0 = n_co * sigma("Co-59", "sigma_a") * 1e-24
    ss0 = n_co * sigma("Co-59", "sigma_s_bound") * 1e-24
    g1 = m.g_from_xs("cyl", 0.05, sa0 / 10, ss0 / 10)
    g0 = m.g_from_xs("cyl", 0.05, sa0, ss0)
    text = (r"سیم کبالتی با شعاع $0.5\ \mathrm{mm}$ در ۲۲۰۰ متر بر ثانیه $\Sigma_\mathrm a=" + num(sa0, ".3f")
            + r"\ \mathrm{cm^{-1}}$ دارد. اگر سیم از آلیاژی باشد که چگالی عددی کبالت در آن یک‌دهم است، $x$ و $G$ (با تقریب گویا) چه می‌شوند؟ "
            "کاهش آهنگ به علت خودحفاظی، $1-G$، پیش از رقیق کردن چند برابر مقدار آن پس از رقیق کردن است؟")
    x0, x1 = sa0 * 0.1, sa0 * 0.01
    ans = ("$x$ از $" + num(x0, ".3f") + "$ به $" + num(x1, ".4f") + "$ می‌رسد و $G$ گویا از $" + num(1 / (1 + x0), ".3f")
           + "$ به $" + num(1 / (1 + x1), ".3f") + "$. کاهش $1-G$ از $" + num(1 - 1 / (1 + x0), ".3f") + "$ به $"
           + num(1 - 1 / (1 + x1), ".4f") + "$ می‌رسد: اولی $" + num((1 - 1 / (1 + x0)) / (1 - 1 / (1 + x1)), ".1f")
           + "$ برابر دومی است، نه ده برابر. مقدار دقیق استوانه، با پراکندگی، $" + num(g0, ".4f") + "$ و $" + num(g1, ".4f") + "$ است.")
    return Exercise(3, text, ans)


def ex_shot():
    lam = m.decay_const(2.245 * 60)
    fr = m.delivered_fraction(lam, 0.0, 60.0, 6.0, 0.0)
    fr2 = m.delivered_fraction(lam, 0.0, 60.0, 30.0, 0.0)
    text = (r"نیمه‌عمر آلومینیم ۲۸ برابر $2.245$ دقیقه است. نمونه‌ای $60$ ثانیه در لوله پنوماتیکی می‌ماند و $6$ ثانیه بعد به آشکارساز می‌رسد. "
            "فعالیت در لحظه رسیدن چه کسری از فعالیت اشباع است؟ اگر راه برگشت $30$ ثانیه طول بکشد، چه؟ شار هنگام رفت را نادیده بگیرید.")
    ans = (r"$(1-e^{-\lambda t})\,e^{-\lambda t_\mathrm{out}}=" + num(fr, ".3f") + "$ (@eq-ch26-shot). با $30$ ثانیه، $"
           + num(fr2, ".3f") + "$: $" + num(100 * (1 - fr2 / fr), ".0f") + "$ درصد کمتر (پایه: $6$ ثانیه).")
    return Exercise(3, text, ans)


def ex_best():
    from scipy.optimize import brentq
    lam = m.decay_const(2.245 * 60)
    x = brentq(lambda y: math.exp(y) - 1 - y - lam * 30.0, 1e-3, 5)
    text = (r"برای آلومینیم ۲۸، زمان تخلیه و بارگذاری (گذاشتن، برگرداندن و برداشتن نمونه) $30$ ثانیه است. طول تابشی را پیدا کنید که فعالیت در هر ثانیه از وقت لوله را بیشینه کند. "
            r"شرط $e^{x}-1-x=\lambda t_\mathrm{turn}$ با $x=\lambda t$ را با روش نیوتن از $x_0=0.5$ حل کنید (@eq-ch26-g-best).")
    ans = (r"$\lambda t_\mathrm{turn}=" + num(lam * 30, ".4f") + "$. ریشه $x=" + num(x, ".3f") + r"$ است، پس $t=" + num(x / lam, ".0f")
           + r"\ \mathrm{s}$، حدود $" + num(x / math.log(2), ".2f") + "$ نیمه‌عمر. این همان شرط مماس درس @sec-ch25-h-optimum است، در مقیاس دقیقه.")
    return Exercise(4, text, ans)


def ex_twice():
    p = 0.6
    r1, r2 = return_number(0.1), return_number(0.1 * math.sqrt(2))
    d = 2.2
    pair = m.return_pair(0.1, d, dep.D2, dep.L2)
    near = 1 / (1 + p * (r1 + pair))
    one = 1 / (1 + p * r1)
    text = (r"دو میله یکسان با شعاع $1\ \mathrm{mm}$ و احتمال جذب $P=0.6$ در آب‌اند و فاصله مرکزهایشان $2.2\ \mathrm{cm}$ است. عدد بازگشت هر میله $r="
            + num(r1, ".3f") + r"$ و جمله همسایه $r_{12}=" + num(pair, ".4f") + r"$ است. دستگاه @eq-ch26-array را بنویسید و حل کنید. "
            "شار رسنده به هر میله چند درصد کمتر از میله تنهاست؟")
    ans = (r"تقارن می‌گوید دو شار رسنده برابرند، پس $(1+Pr+Pr_{12})\,\phi_\mathrm{inc}=\phi_0$ و $\phi_\mathrm{inc}/\phi_0=" + num(near, ".4f") + "$. میله تنها: $" + num(one, ".4f")
           + "$. کاهش: $" + num(100 * (1 - near / one), ".1f") + "$ درصد (پایه: میله تنها).")
    return Exercise(4, text, ans)


def ex_batches():
    def nb(c, t):
        return math.floor(c / (t + 1.0))
    a = [nb(39.9, t) for t in (7, 5, 2)]
    b = [nb(40.14, t) for t in (7, 5, 2)]
    text = ("یک چرخه رآکتور $40.14$ روز کار با توان کامل دارد و هر نوبت، نوبت آخر هم، جز خود تابش یک روز برای تخلیه و بارگذاری می‌گیرد. "
            "شمار نوبت‌ها را برای تابش هفت‌روزه (لوتسیم)، پنج‌روزه (ید) و دوروزه (مس) حساب کنید. اگر چرخه $39.9$ روز باشد، کدام عوض می‌شود؟ "
            "چرا تغییر کوچکی در طول چرخه گاهی اثر بزرگی دارد؟")
    ans = ("با $40.14$ روز: $" + str(b[0]) + "$، $" + str(b[1]) + "$ و $" + str(b[2]) + "$ نوبت. با $39.9$ روز: $" + str(a[0]) + "$، $"
           + str(a[1]) + "$ و $" + str(a[2]) + "$. فقط لوتسیم عوض می‌شود: $" + num(100 * (1 - a[0] / b[0]), ".0f")
           + "$ درصد کمتر (پایه: $40.14$ روز). شمار نوبت عدد صحیح است؛ پنج نوبت هشت‌روزه دقیقاً $40$ روز می‌خواهد.")
    return Exercise(4, text, ans)


def ex_design_target():
    q = {c["case"]: float(c["got"]) for c in csv.DictReader(open(PUZZLE, encoding="utf-8"))}   # 4 cm rods, Monte Carlo
    text = (r"دو گرم طلا دارید و باید آن را در آب تله شار بگذارید. دست‌کم سه شکل را مقایسه کنید: یک میله، دو میله با فاصله، و ورقه‌هایی کنار هم یا جدا از هم. "
            "برای هر شکل سه اثر (خودحفاظی حرارتی، خودحفاظی تشدیدی و افت شار در آب) را جدا حساب کنید و بگویید کدام اثر را نمی‌توانید با رابطه‌های این فصل حساب کنید.")
    ans = ("معیار پاسخ کامل: (۱) برای هر شکل $x$، $G_\\mathrm{th}$، $G_\\mathrm{epi}$ و $F_\\mathrm{inc}$ جدا؛ (۲) دو نقطه مرجع با طول $4\\ \\mathrm{cm}$: "
           "یک میله $" + num(q["1"] / 2, ".3f") + "$ و دو میله با فاصله $2.2\\ \\mathrm{cm}$ $" + num(q["2"] / 2, ".3f")
           + "$ برابر آهنگ اسمی؛ (۳) گفتن این‌که دو ورقه چسبیده یک ورقه‌اند، و دو ورقه جدا در انرژی تشدید هم شار رسنده به یکدیگر را کم می‌کنند، "
           "که رابطه‌های این فصل آن را ندارند؛ (۴) نتیجه فیزیک است، نه طرح هدف.")
    return Exercise(5, text, ans, design=True)


def ex_design_positions():
    se = ch10_sigma_eff()
    text = (r"برای سه هدف فصل @sec-ch25 (لوتسیم، اکسید تلوریم و مس) و چهار جایگاه (تله شار، قلب، بازتابنده و لوله پنوماتیکی) یک جدول مقایسه بسازید. "
            "ستون‌ها را خودتان انتخاب کنید. برای هر خانه بگویید عدد از کجا آمده است: محک، مدل کتاب یا فرض آموزشی. کدام خانه خالی می‌ماند؟")
    ans = (r"معیار پاسخ کامل: (۱) $\phi_\mathrm{th}$ و $f$ هر جایگاه با منبع؛ (۲) گفتن این‌که $f$ برای جایگاه بدون هدف است و هدف آن را عوض می‌کند؛ "
           r"(۳) ضریب خودحفاظی و $F_\mathrm{inc}$ هر هدف؛ (۴) افت شار کل تله شار با $\Sigma_\mathrm{eff}=" + num(se, ".4f")
           + r"\ \mathrm{cm^{-1}}$، بدون آن‌که در ضریب همسایه‌ها هم شمرده شود؛ (۵) خانه‌های خالی: شار بازتابنده و لوله را هیچ محکی منتشر نکرده است؛ "
           "(۶) جدول جایگاه «بهترین» را نام نمی‌برد مگر معیار آن را بگوید.")
    return Exercise(5, text, ans, design=True)


def build():
    return [ex_chord(), ex_foil(), ex_wire(), ex_sigmab(), ex_gtot(), ex_rcd(), ex_return(), ex_dep(),
            ex_dilute(), ex_shot(), ex_best(), ex_twice(), ex_batches(), ex_design_target(), ex_design_positions()]


if __name__ == "__main__":
    write(26, "موقعیت‌های پرتودهی و طراحی مفهومی هدف",
          "پانزده تمرین زیر در پنج سطح مرتب شده‌اند. تمرین‌های «طراحی باز» یک پاسخ یکتا ندارند؛ معیار پاسخ کامل آن‌ها "
          "در پیوست @sec-app-g آمده است. داده‌ها از پیوست‌های @sec-app-c و @sec-app-d خوانده می‌شوند. "
          "همه پاسخ‌های عددی نتیجه آموزشی‌اند، نه مقدار طراحی.",
          build(), [])
