"""Chapter 25 exercises and answers (D-006). Every answer number is computed.

Inputs are register values, the chapter's model functions, or illustrative
values stated in the exercise text as «مقدار فرضی آموزشی». The «بررسی درک»
answers live in the chapter summary, so no self-check block is written here.

    python companion/ch25/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import m, data
from homayoun.exercises import Exercise, write
from l_c_coupled import lu_pair
from l_f_trace import trace_activity
from l_g_sched import unit_activity
import l_g_sens

DAY, HOUR = c.DAY, c.HOUR
MU = r"\mu"


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


# ---------------------------------------------------------------- level 1
def ex_rate():
    sc = c.lu_direct()
    s0, i0, _ = c.xsd("Lu-176")
    phi, f = sc["p"]["phi_th"], sc["p"]["f"]
    th = sc["g"] * s0 * c.BARN * phi
    ep = i0 * c.BARN * phi / f
    text = (r"یک هدف لوتسیم در جایگاه تله شار است ($\phi_\mathrm{th}="
            + num(phi, ".4e") + r"\ \mathrm{cm^{-2}\,s^{-1}}$ و $f=" + num(f, ".0f")
            + r"$، میانگین تله شار پر از آب). با $\sigma_0=" + num(s0, ".0f")
            + r"\ \mathrm{b}$، $I_0=" + num(i0, ".0f") + r"\ \mathrm{b}$ و $g="
            + num(sc["g"], ".3f") + "$ آهنگ گیراندازی هر اتم لوتسیم ۱۷۶ و سهم بخش اپی‌ترمال را "
            "حساب کنید (درس @sec-ch25-c-rate). چرا استفاده از "
            r"$\phi_2$ به‌جای $\phi_\mathrm{th}$ در این ضرب خطاست؟ "
            r"اگر هدف نوترون حرارتی را چنان جذب کند که $\phi_\mathrm{th}$ و $f$ درون آن هر دو نصف شوند، "
            "جمله اپی‌ترمال، سهم آن و کل آهنگ چه می‌شوند؟")
    ans = ("$R=g\\sigma_0\\phi_\\mathrm{th}+I_0\\phi_\\mathrm{th}/f=" + num(th, ".3e") + "+" + num(ep, ".3e")
           + "=" + num(th + ep, ".4e") + r"\ \mathrm{s^{-1}}$؛ سهم اپی‌ترمال "
           + mq(100 * ep / (th + ep), ".1f", r"\%") + " (پایه: کل آهنگ). "
           r"سطح مقطع ۲۲۰۰ متر بر ثانیه برای شار $n_\mathrm{th}v_0$ تعریف شده است؛ $\phi_2$ با سرعت میانگین "
           r"$\bar v$ ساخته می‌شود و دنباله اپی‌ترمال زیر $0.625$ الکترون‌ولت را هم دارد، پس بزرگ‌تر است. "
           r"اگر $\phi_\mathrm{th}$ و $f$ هر دو نصف شوند، $\phi_\mathrm{th}/f$ همان می‌ماند: جمله اپی‌ترمال عوض نمی‌شود، "
           "سهمش به " + mq(100 * ep / (th / 2 + ep), ".1f", r"\%") + " می‌رسد و کل آهنگ به "
           + mq((th / 2 + ep) / (th + ep), ".2f") + " برابر کم می‌شود.")
    return Exercise(1, text, ans)


def ex_sat():
    lam = m.lam("Cu-64")
    t95 = math.log(20) / lam / HOUR
    text = ("مس ۶۴ نیمه‌عمر $12.7$ ساعت دارد. در تابش با آهنگ تولید ثابت، (الف) ضریب "
            "اشباع پس از $12.7$ و $25.4$ ساعت و (ب) زمان رسیدن به ۹۵ درصد اشباع "
            "را حساب کنید (درس @sec-ch25-c-sat).")
    ans = ("(الف) $1-e^{-\\lambda t}=" + num(1 - math.exp(-lam * 12.7 * HOUR), ".4f")
           + "$ و $" + num(1 - math.exp(-lam * 25.4 * HOUR), ".4f") + "$؛ (ب) "
           + mq(t95, ".1f", r"\mathrm{h}") + " یعنی " + mq(t95 / (math.log(2) / lam / HOUR), ".2f")
           + " نیمه‌عمر (پایه: اشباع هدف ثابت).")
    return Exercise(1, text, ans)


def ex_regime():
    sc, p, b, a = lu_pair()
    text = ("برای زنجیره لوتسیم ۱۷۶ در تله شار، نسبت $\\rho=b/a$ را حساب کنید که $b$ آهنگ "
            "مصرف هدف و $a=\\lambda+\\sigma_\\mathrm{b}\\phi_\\mathrm{th}$ آهنگ اتلاف فراورده است. این "
            "نسبت چه می‌گوید؟ (درس @sec-ch25-d-regimes)")
    ans = ("$b=" + num(b, ".3e") + r"$، $a=" + num(a, ".3e") + "$، " + "$\\rho=" + num(b / a, ".4f")
           + "$. $\\rho<1$ یعنی هدف کندتر از فراورده کم می‌شود. بیشینه برای هر $\\rho>0$ وجود دارد، "
           "چون هدف سرانجام تمام می‌شود. هرچه $\\rho$ کوچک‌تر باشد، بیشینه در زمان بی‌بعد $at$ دیرتر "
           "می‌آید، بلندتر و پهن‌تر است، و در $\\rho\\to0$ به سطح اشباع تبدیل می‌شود. با $\\rho="
           + num(b / a, ".2f") + "$ بیشینه روشن است: در $t^{*}=" + num(m.t_max(b, a) / DAY, ".1f")
           + "$ روز، با " + mq(m.n_max(1.0, p, b, a) / (p / a), ".2f")
           + " برابر سطحی که هدف ثابت به آن می‌رسید.")
    return Exercise(1, text, ans)


# ---------------------------------------------------------------- level 2
def ex_two_step():
    sc, p, b, a = lu_pair()
    lam = sc["lam177"]
    n0 = c.lu_atoms(sc)["n176"]
    t = sc["t_irr"]
    A = float(m.two_step(n0, p, b, a, t)) * lam
    ts = m.t_max(b, a)
    Am = m.n_max(n0, p, b, a) * lam
    text = ("این تمرین را با $p=R_{176}(1-\\beta_\\mathrm{m})$ (آهنگ تولید لوتسیم ۱۷۷ به ازای هر اتم "
            "لوتسیم ۱۷۶)، $b$ و $a$ تمرین قبل و $n_0$ اتم لوتسیم ۱۷۶ در ۱۰ میلی‌گرم لوتسیم "
            "$60$ درصد غنی حساب کنید. (الف) فعالیت لوتسیم ۱۷۷ در پایان $7$ روز، (ب) $t^*$ و (ج) فعالیت "
            "در $t^*$ را بیابید (@eq-ch25-two-step، @eq-ch25-tmax).")
    ans = ("(الف) " + mq(A / 1e12, ".3f", r"\mathrm{TBq}") + "؛ (ب) " + mq(ts / DAY, ".2f", r"\mathrm{d}")
           + "؛ (ج) " + mq(Am / 1e12, ".3f", r"\mathrm{TBq}") + ". نسبت $A(7\\,\\mathrm{d})/A_\\mathrm{max}="
           + num(A / Am, ".4f") + "$ (پایه: بیشینه).")
    return Exercise(2, text, ans)


def ex_degenerate():
    a = 2.0e-6
    p, n0 = 1.0e-7, 1.0e20
    t = 1 / a
    text = ("اگر $a=b=2.0\\times10^{-6}\\ \\mathrm{s^{-1}}$، $p=10^{-7}\\ \\mathrm{s^{-1}}$ و "
            "$n_0=10^{20}$، حد $N(t)=pn_0te^{-at}$ را از فرمول عمومی بسازید و "
            "زمان و مقدار بیشینه را بیابید.")
    ans = ("$t^*=1/a=" + num(t / DAY, ".3f") + r"\ \mathrm{d}$، "
           "$N_\\mathrm{max}=pn_0/(ea)=" + num(p * n0 / (math.e * a), ".4e") + "$. برای بررسی، "
           "فرمول عمومی با $b=a(1+10^{-6})$ به "
           + mq(float(m.two_step(n0, p, a * (1 + 1e-6), a, t)), ".4e") + " می‌رسد.")
    return Exercise(2, text, ans)


def ex_harvest():
    l2, l3 = m.lam("Yb-177"), m.lam("Lu-177")
    text = ("پس از پایان تابش، ایتربیم ۱۷۷ باقی‌مانده با واپاشی بتا فقط لوتسیم ۱۷۷ می‌سازد. "
            "زمان بیشینه فعالیت لوتسیم ۱۷۷ پس از پایان تابش و نسبت بیشینه به مقدار "
            "پایان تابش را برای حالتی که در لحظه صفر $A_{Yb}=2A_{Lu}$ است بیابید "
            "(درس @sec-ch25-e-harvest).")
    a2, a3 = 2.0, 1.0
    # activity of Lu: A3(t)=A3(0)e^{-l3 t}+A2(0)*l3/(l3-l2)*(e^{-l2 t}-e^{-l3 t})
    A3 = lambda t: a3 * math.exp(-l3 * t) + a2 * l3 / (l3 - l2) * (math.exp(-l2 * t) - math.exp(-l3 * t))
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda t: -A3(t), bounds=(0, 200 * HOUR), method="bounded",
                          options={"xatol": 1.0})
    ans = ("بیشینه $A_3(t)$ از $\\mathrm{d}A_3/\\mathrm{d}t=0$ می‌آید؛ برای $A_2(0)=2A_3(0)$ "
           "در " + mq(res.x / HOUR, ".1f", r"\mathrm{h}") + " با $A_3=" + num(-res.fun, ".4f")
           + "A_3(0)$ (پایه: فعالیت لوتسیم در لحظه صفر). حالت $A_2(0)=0$ بیشینه ندارد.")
    return Exercise(2, text, ans)


def ex_sa():
    sc = c.lu_direct()
    a = c.lu_atoms(sc)
    n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    z = c.lu_left(n)
    sa = c.sa_lu_left(n)
    free = c.sa_free_gbq_per_mg("Lu-177")
    left = z["atoms"] / a["n_total"]
    text = ("ده میلی‌گرم لوتسیم با $60$ درصد لوتسیم ۱۷۶، $7$ روز در تله شار تابش می‌بیند. (الف) چه کسری از "
            "اتم‌های لوتسیم در پایان تابش هنوز لوتسیم است؟ (ب) چه کسری از لوتسیم **باقی‌مانده** لوتسیم ۱۷۷ است؟ "
            "(ج) فعالیت ویژه عنصر چقدر است و چند درصد فعالیت ویژه بی‌حامل؟ (درس @sec-ch25-f-sa)")
    ans = ("(الف) " + mq(left, ".3f") + "؛ بقیه هافنیم شده‌اند. (ب) "
           + mq(n[2] / a["n_total"], ".4f") + " اتم لوتسیم ۱۷۷ در هر اتم آغازین، تقسیم بر " + mq(left, ".3f")
           + "، یعنی " + mq(100 * z["x177"], ".1f", r"\%") + ". (ج) " + mq(sa, ".0f", r"\mathrm{GBq/mg}")
           + " در برابر " + mq(free, ".4g", r"\mathrm{GBq/mg}") + "، یعنی "
           + mq(100 * sa / free, ".1f", r"\%") + " (پایه: بی‌حامل). اگر مخرج را اشتباهی لوتسیم هدف تازه "
           "بگیرید، " + mq(n[2] * sc["lam177"] / 1e9 / sc["mass_mg"], ".0f") + " به دست می‌آید.")
    return Exercise(2, text, ans)


# ---------------------------------------------------------------- level 3
def ex_enrich():
    rows = []
    for th in (data.abundance("Lu-176"), 0.60, 0.99):
        sc = c.lu_direct()
        a = c.lu_atoms(sc, th)
        n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
        rows.append(n[2] * sc["lam177"] / 1e9)
    text = ("با همان ۱۰ میلی‌گرم لوتسیم و $7$ روز تابش، فعالیت لوتسیم ۱۷۷ را برای غنای "
            "طبیعی، $60$ و $99$ درصد حساب کنید و نسبت‌های فعالیت را با نسبت غناها بسنجید؛ "
            "انحراف از تناسب از کجا می‌آید؟ (درس @sec-ch25-f-enrich). غنا فقط یک عدد داده‌شده است.")
    ans = ("فعالیت‌ها: " + "، ".join(mq(x, ".1f", r"\mathrm{GBq}") for x in rows)
           + ". نسبت $99/60$ برابر " + mq(rows[2] / rows[1], ".3f") + " در برابر نسبت غناها "
           + mq(0.99 / 0.60, ".3f") + " (پایه: فعالیت در ۶۰ درصد)؛ تقریباً متناسب است. "
           "انحراف از تناسب فقط از لوتسیم ۱۷۵ می‌آید که طی تابش لوتسیم ۱۷۶ تازه می‌سازد "
           "(مصرف هدف به غنا بستگی ندارد). هدف طبیعی بیشترین سهم لوتسیم ۱۷۵ را دارد، پس نسبت "
           "طبیعی به ۶۰ درصد (" + mq(rows[0] / rows[1], ".4f") + ") از نسبت غناها ("
           + mq(data.abundance("Lu-176") / 0.60, ".4f") + ") بزرگ‌تر است؛ و هدف ۶۰ درصد "
           "نسبت به ۹۹ درصد سهم لوتسیم ۱۷۵ بیشتری دارد، پس نسبت ۹۹ به ۶۰ از نسبت غناها کمتر است. "
           "این‌ها فعالیت‌اند، نه فعالیت ویژه: مخرج فعالیت ویژه، لوتسیم باقی‌مانده، در سه هدف یکسان نیست.")
    return Exercise(3, text, ans)


def ex_trace():
    sc = c.lu_direct()
    ppm = 5.0
    a_co = trace_activity(ppm, sc["mass_mg"], "Co", "Co-59", "Co-60", 1.0, sc["t_irr"])
    text = ("در هدف ۱۰ میلی‌گرمی لوتسیم، " + "$5$ ppm (جرمی) کبالت وجود دارد (مقدار فرضی آموزشی). "
            "فعالیت کبالت ۶۰ در پایان تابش $7$ روزه در تله شار و نسبت آن به فعالیت لوتسیم ۱۷۷ "
            "را بیابید (درس @sec-ch25-g-trace).")
    a = c.lu_atoms(sc)
    n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    ans = (mq(a_co / 1e3, ".3f", r"\mathrm{kBq}") + "؛ نسبت به لوتسیم ۱۷۷ در همان لحظه "
           + mq(a_co / (n[2] * sc["lam177"]), ".2e") + " (نسبت دو فعالیت). این عدد "
           "حد دارویی نیست.")
    return Exercise(3, text, ans)


def ex_optimum():
    lam = m.lam("I-131")
    out = []
    for tau in (0.5, 1.0, 3.0):
        T = m.optimum_simple_rate(lam, tau * DAY)
        out.append((tau, T / DAY))
    text = ("برای ید ۱۳۱ بدون سوختن، شرط مماس $e^{\\lambda T}=1+\\lambda(T+\\tau)$ را برای "
            "$\\tau=0.5,1,3$ روز حل کنید و $T^*$ را بیابید (@eq-ch25-tangent). "
            "سپس بگویید با افزایش $\\tau$ چه می‌شود.")
    ans = ("؛ ".join(f"$\\tau={t}\\ \\mathrm{{d}}$: $T^*={x:.3f}\\ \\mathrm{{d}}$" for t, x in out)
           + ". با بزرگ‌تر شدن $\\tau$ بهینه به تابش طولانی‌تر می‌رود، چون هزینه ثابت هر دوره "
           "میان زمان بیشتری تقسیم می‌شود.")
    return Exercise(3, text, ans)


def ex_sens():
    T = 7 * DAY
    base = float(l_g_sens.a_eob(T))
    up = float(l_g_sens.a_eob(T, phi=1.10)) / base - 1
    e = l_g_sens.elasticity("phi", T)
    text = ("شار را ۱۰ درصد بالا ببرید (تمام آهنگ‌ها و سوختن با هم). تغییر نسبی "
            "فعالیت $7$ روزه لوتسیم را با شبیه‌سازی کامل و با کشسانی $E=\\mathrm{d}\\ln A/\\mathrm{d}\\ln\\phi$ "
            "مقایسه کنید (درس @sec-ch25-h-sens).")
    ans = ("شبیه‌سازی: " + mq(100 * up, "+.2f", r"\%") + "؛ کشسانی " + mq(e, ".4f")
           + " و تقریب خطی " + mq(100 * e * 0.10, "+.2f", r"\%") + " (پایه: فعالیت پایه). "
           "کشسانی کمتر از یک است چون مصرف هدف و سوختن فراورده هم با شار بزرگ می‌شوند.")
    return Exercise(3, text, ans)


# ---------------------------------------------------------------- level 4
def ex_cu():
    cu = c.cu_scenario("trap")
    cc = c.cu_scenario("core")
    n63 = cu["cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu") * data.abundance("Cu-63")
    a_ng = float(m.two_step(n63, cu["r63"], cu["r63"], cu["lam64"], cu["t_irr"])) * cu["lam64"] / 1e9
    nz = cc["zn_mg"] * 1e-3 * c.NA / m.element_weight("Zn") * data.abundance("Zn-64")
    a_np = float(m.two_step(nz, cc["r_np"], cc["r_np"], cc["lam64"], cc["t_irr"])) * cc["lam64"] / 1e9
    text = ("مس ۶۴ را از دو مسیر بسنجید: Cu-63(n,γ) با ۱۰۰ میلی‌گرم مس طبیعی در تله شار و "
            "Zn-64(n,p) با یک گرم فلز روی طبیعی در شار سریع قلب (کران بالا). فعالیت پایان تابش "
            "$2$ روزه و فعالیت ویژه نسبی هر مسیر را مقایسه کنید (درس @sec-ch25-i-cu64).")
    ans = ("(n,γ): " + mq(a_ng, ".1f", r"\mathrm{GBq}") + "، (n,p): " + mq(a_np, ".1f", r"\mathrm{GBq}")
           + ". فعالیت ویژه (n,γ) تنها " + mq(a_ng / cu["cu_mg"] / c.sa_free_gbq_per_mg("Cu-64"), ".2e")
           + " برابر فعالیت ویژه بی‌حامل است. در مسیر (n,p) فعالیت ویژه را مس پایدار درون فلز روی "
           "تعیین می‌کند؛ هر چه این مس کمتر باشد، فراورده به حالت بی‌حامل نزدیک‌تر است. "
           "شار سریع کران بالاست.")
    return Exercise(4, text, ans)


def ex_verify():
    sc = c.lu_direct()
    a = c.lu_atoms(sc)
    net = c.lu_network(sc, with_ingrowth=False)
    n = net.advance([a["n175"], a["n176"], 0, 0], 3 * DAY, True)
    _, p, b, aa = lu_pair()
    ana = float(m.two_step(a["n176"], p, b, aa, 3 * DAY))
    text = ("راستی‌آزمایی: شبکه چهارگره‌ای لوتسیم (با نمایی ماتریسی) را بدون ورود از لوتسیم ۱۷۵ "
            "برای $3$ روز اجرا کنید و تعداد اتم‌های لوتسیم ۱۷۷ را با فرمول تحلیلی دوگام "
            "بسنجید. فرمول تحلیلی کدام مسیر تولید را در بر ندارد؟ ")
    ans = ("شبکه: " + mq(n[2], ".6e") + "، تحلیلی " + mq(ana, ".6e") + "؛ تفاوت نسبی "
           + mq((n[2] - ana) / ana, ".1e") + " (پایه: مقدار تحلیلی). تفاوت باقی‌مانده "
           "از گذار ایزومری لوتسیم ۱۷۷m به لوتسیم ۱۷۷ است که مدل دوگام ندارد.")
    return Exercise(4, text, ans)


# ---------------------------------------------------------------- level 5
def ex_design_sched():
    rows = []
    for T in (3, 5, 7):
        rows.append(unit_activity("lu", "trap", T))
    text = ("**طراحی باز.** برنامه هفتگی چهار فراورده (لوتسیم ۱۷۷، ید ۱۳۱، مس ۶۴ و "
            "مولیبدن ۹۹) را با جایگاه‌های محدود تله شار و قلب بچینید. معیارهای خود "
            "(کمترین تعداد هدف، کمینه روز-جایگاه تله شار، یا پایداری در برابر تقاضا) را بنویسید، "
            "فضای ممکن را بشمارید و پاسخ را با افزایش تقاضای لوتسیم به $1.5$ برابر "
            "بیازمایید (درس @sec-ch25-h-sched). ادعای کفایت یا حد بهره‌برداری نکنید.")
    ans = ("معیار پاسخ کامل: (۱) فعالیت هر هدف لوتسیم در لحظه تحویل، پس از ۳، ۵ و ۷ روز تابش در تله شار، "
           "به ترتیب " + "، ".join(mq(x, ".0f", r"\mathrm{GBq}") for x in rows)
           + "؛ (۲) شمارش ترکیب‌های ممکن (در برنامه `l_g_sched`: ۳۸۴۱۶ ترکیب)؛ (۳) نشان‌دادن "
           "این‌که معیار «کمترین تعداد هدف» همه را در تله شار می‌گذارد ولی «کمترین روز-جایگاه تله شار» "
           "ید را به قلب می‌برد؛ (۴) بررسی ۱٫۵ برابر تقاضا که ممکن است برنامه را نشدنی کند، و وارسی این‌که برنامه جز بودجه روز-جایگاه در تقویم هفته هم جا می‌شود؛ "
           "(۵) نتیجه‌گیری بدون ادعای طراحی.")
    return Exercise(5, text, ans, design=True)


def ex_design_route():
    text = ("**طراحی باز.** برای تأمین لوتسیم ۱۷۷ میان مسیر مستقیم (لوتسیم ۱۷۶) و مسیر غیرمستقیم "
            "(ایتربیم ۱۷۶) در یک جایگاه، فهرستی از معیارها (فعالیت در تحویل، فعالیت ویژه، "
            "ناخالصی ایزومری، جرم هدف) بسازید، هر کدام را با ابزارهای فصل اندازه بگیرید و "
            "تصمیم را در قالب یک سند تصمیم بنویسید. غنا را فقط "
            "یک عدد داده‌شده بگیرید (درس @sec-ch25-h-trade).")
    sc = c.lu_direct()
    a = c.lu_atoms(sc)
    n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], sc["t_irr"], True)
    sy = c.yb_scenario()
    ay = c.yb_atoms(sy)
    ny = c.yb_network(sy).advance([ay["n176"], 0, 0, ay["n174"], 0, 0], sy["t_irr"], True)
    ans = ("نقاط مرجع: مستقیم " + mq(n[2] * sc["lam177"] / 1e9, ".0f", r"\mathrm{GBq}")
           + " با $10\\ \\mathrm{mg}$؛ غیرمستقیم " + mq(ny[2] * sc["lam177"] / 1e9, ".0f", r"\mathrm{GBq}")
           + " با $1\\ \\mathrm{g}$ ایتربیم (پایان تابش $7$ روزه). پاسخ کامل: جدول معیارها، "
           "حساسیت به سطح مقطع لوتسیم ۱۷۷، ایزومر ۱۷۷m تقریباً فقط در مسیر مستقیم، فعالیت "
           "ویژه نزدیک سقف بی‌حامل فقط در مسیر غیرمستقیم، و تصریح این‌که این نتیجه آموزشی است.")
    return Exercise(5, text, ans, design=True)


def build():
    return [ex_rate(), ex_sat(), ex_regime(), ex_two_step(), ex_degenerate(),
            ex_harvest(), ex_sa(), ex_enrich(), ex_trace(), ex_optimum(),
            ex_sens(), ex_cu(), ex_verify(), ex_design_sched(),
            ex_design_route()]


if __name__ == "__main__":
    ex = build()
    write(25, "معادله فعال‌سازی و بهینه‌سازی پرتودهی",
          "پانزده تمرین زیر در پنج سطح مرتب شده‌اند. تمرین‌های «طراحی باز» یک پاسخ "
          "یکتا ندارند؛ معیار پاسخ کامل آن‌ها در پیوست @sec-app-g آمده است. "
          "داده‌ها از پیوست‌های @sec-app-c و @sec-app-d خوانده می‌شوند؛ ورودی «مقدار فرضی "
          "آموزشی» فقط برای تمرین است. همه پاسخ‌های عددی نتیجه آموزشی‌اند، نه مقدار طراحی.",
          ex, [])
