"""Chapter 20 exercises and answers (D-006). Every number below is computed.

Inputs are register values through common, the chapter's model functions,
or illustrative values stated in the exercise text as «مقدار فرضی آموزشی».
The «بررسی درک» answers live in the chapter summary (no self-check block).

    python companion/ch20/exercises.py
"""
from __future__ import annotations

import math

import common as c
from common import model as m
from homayoun.exercises import Exercise, fa, write


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    return "$" + num(x, spec) + (r"\ \mathrm{" + unit + "}" if unit else "") + "$"


W38 = c.water(c.T_IN)
WM = c.props()


def ex_dh():
    g, w = 3.0e-3, 60.0e-3
    dh = m.slot_dh(w, g)
    text = ("کانالی مستطیلی $60\\times3\\ \\mathrm{mm}$ دارید. (الف) قطر هیدرولیکی آن را حساب کنید و با $2g$ مقایسه کنید. "
            "(ب) اگر آب $38$ درجه با سرعت $2\\ \\mathrm{m/s}$ در آن برود، عدد رینولدز چقدر است و جریان آرام است یا آشفته؟")
    re = m.reynolds(W38["rho"], 2.0, dh, W38["mu"])
    ans = ("(الف) " + mq(dh * 1e3, ".4f", "mm") + "، " + mq((1 - dh / (2 * g)) * 100, ".2f")
           + " درصد کمتر از $2g=6\\ \\mathrm{mm}$. (ب) $\\mathrm{Re}=$" + mq(re, ".0f") + "؛ آشفته.")
    return Exercise(1, text, ans)


def ex_laminar():
    g, v = 2.23e-3, 0.1
    G = m.laminar_dpdx(W38["mu"], v, g)
    text = ("آب $38$ درجه با سرعت میانگین $0.1\\ \\mathrm{m/s}$ میان دو صفحه عریض با فاصله $2.23\\ \\mathrm{mm}$ جریان آرام دارد. "
            "(الف) شیب فشار و افت در $0.625\\ \\mathrm{m}$ را حساب کنید. (ب) سرعت بیشینه و تنش دیواره چقدرند؟")
    ans = ("(الف) " + mq(G, ".1f", "Pa/m") + "، افت " + mq(G * 0.625, ".1f", "Pa") + ". (ب) "
           + mq(0.15, ".3f", "m/s") + " و " + mq(6 * W38["mu"] * v / g, ".4f", "Pa") + ".")
    return Exercise(1, text, ans)


def ex_fanning():
    re = 3.0e4
    fd = m.f_blasius(re)
    text = ("در $\\mathrm{Re}=3\\times10^4$، ضریب بلازیوس را به دو شکل دارسی و فانینگ بنویسید. اگر کسی ضریب فانینگ را در @eq-ch20-darcy "
            "بگذارد، افت را چند برابر اشتباه می‌دهد؟")
    ans = ("دارسی " + mq(fd, ".5f") + "، فانینگ " + mq(fd / 4, ".5f") + "؛ افت یک‌چهارم مقدار درست می‌شود.")
    return Exercise(1, text, ans)


def ex_colebrook():
    re = 1.0e4
    f, it, hist = m.f_colebrook(re, 0.0, f0=0.03)
    text = ("رابطه کول‌بروک را برای دیواره صاف در $\\mathrm{Re}=10^4$ با تکرار حل کنید: از حدس $f_0=0.03$ آغاز کنید و سه گام با دست بروید. نتیجه را با بلازیوس مقایسه کنید.")
    ans = ("گام‌ها $x$: " + "، ".join(mq(x, ".4f") for x in hist[1:4]) + "؛ $f=$" + mq(f, ".5f")
           + " (" + fa(it) + " گام تا $10^{-12}$)؛ بلازیوس " + mq(m.f_blasius(re), ".5f") + ".")
    return Exercise(2, text, ans)


def ex_borda():
    sig = 0.5
    text = ("آب با $3\\ \\mathrm{m/s}$ از کانالی وارد بخشی می‌شود که سطح مقطعش دو برابر است. (الف) افت انبساط و (ب) بالا رفتن فشار ایستا را حساب کنید "
            "(آب $38$ درجه).")
    d = m.dyn(W38["rho"], 3.0)
    ans = ("(الف) $K_e=0.25$، افت " + mq(0.25 * d, ".0f", "Pa") + ". (ب) $\\varrho v_1^2\\sigma(1-\\sigma)=$" + mq(W38["rho"] * 9 * 0.25, ".0f", "Pa") + ".")
    return Exercise(1, text, ans)


def ex_split():
    q, dp = m.split_power_law([1.0, 1.5, 3.0], 1.0, 1.75)
    text = ("سه راه موازی مقاومت‌های $R$، $1.5R$ و $3R$ دارند و نمای افت همه $n=1.75$ است. سهم هر راه از دبی کل چقدر است؟ برای $n=2$ چطور؟")
    q2, _ = m.split_power_law([1.0, 1.5, 3.0], 1.0, 2.0)
    ans = ("$n=1.75$: " + "، ".join(mq(x, ".4f") for x in q) + "؛ $n=2$: " + "، ".join(mq(x, ".4f") for x in q2) + ".")
    return Exercise(2, text, ans)


def ex_narrow208():
    g = 2.08e-3
    base = c.core()
    nom = base["std"].channels[0]
    w = base["w"]
    v0 = nom.velocity(base["dpc_std"], w["rho"], w["mu"])
    hot = m.Channel("h", c.WIDTH, g, c.L_CH, k_in=nom.k_in, k_out=nom.k_out)
    q = hot.velocity(base["dpc_std"], w["rho"], w["mu"]) / v0 * g / c.GAP
    x = g / c.GAP
    text = ("فاصله دو صفحه یک کانال در همه طول آن $2.08\\ \\mathrm{mm}$ است، نه $2.23$. (الف) نسبت دبی آن به کانال اسمی را با نمای $12/7$ "
            "حساب کنید. (ب) همین را با نمای $1.64$ از @sec-ch20-i-propagation حساب کنید. چرا دو جواب فرق دارند؟ (ج) آب این کانال "
            "چند برابر کانال اسمی گرم می‌شود؟")
    ans = ("(الف) " + mq(x ** (12 / 7), ".3f") + ". (ب) " + mq(x ** 1.64, ".3f")
           + "؛ نمای $1.64$ افت ورود و خروج و عرض محدود کانال را هم در نظر می‌گیرد. حل کامل معادله " + mq(q, ".4f")
           + " می‌دهد. (ج) " + mq(1 / q, ".3f") + " برابر.")
    return Exercise(2, text, ans)


def ex_leak():
    dp = 25.0e3
    q = m.slot_laminar_flow(dp, math.pi * 0.07, 0.15e-3, 0.025, WM["mu"])
    text = ("(درس تکمیلی) درزی حلقوی به قطر $70\\ \\mathrm{mm}$، لقی $0.15\\ \\mathrm{mm}$ و طول $25\\ \\mathrm{mm}$ زیر اختلاف فشار $25\\ \\mathrm{kPa}$ (مقدار فرضی آموزشی) است. "
            "با @eq-ch20-slot-leak، دبی و عدد رینولدز را حساب کنید (آب در دمای میانگین قلب).")
    v = q / (math.pi * 0.07 * 0.15e-3)
    re = m.reynolds(WM["rho"], v, 0.3e-3, WM["mu"])
    ans = ("$Q=$" + mq(q * 3600, ".4f", "m^3/h") + "، سرعت " + mq(v, ".3f", "m/s") + "، $\\mathrm{Re}=$" + mq(re, ".0f") + " (آرام). افت ورود و خروج در این رابطه نیست؛ با آن‌ها دبی کمتر می‌شود.")
    return Exercise(2, text, ans)


def ex_beam():
    al = c.reg("hyd20.al6061")
    d = m.flexural_rigidity(al["E_GPa"] * 1e9, 1.0e-3, al["nu"])
    text = ("صفحه‌ای آلومینیمی ($E=68.9\\ \\mathrm{GPa}$، $\\nu=0.33$) به ضخامت $1.0\\ \\mathrm{mm}$ و عرض آزاد $70\\ \\mathrm{mm}$ لبه‌های گیردار دارد. خیز بیشینه "
            "و میانگین زیر $2\\ \\mathrm{kPa}$ چقدر است؟")
    ans = ("$B=$" + mq(d, ".4f", "N\\,m") + "؛ بیشینه " + mq(m.clamped_wmax(2000, 0.07, d) * 1e6, ".2f", "\\mu m")
           + "، میانگین " + mq(m.clamped_wmean(2000, 0.07, d) * 1e6, ".2f", "\\mu m") + ".")
    return Exercise(2, text, ans)


def ex_miller():
    al = c.reg("hyd20.al6061")
    vc = m.miller_velocity(al["E_GPa"] * 1e9, 1.27e-3, 2.188e-3, 66.4e-3, 998.0, al["nu"])
    text = ("سرعت بحرانی میلر را برای صفحه $1.27\\ \\mathrm{mm}$ آلومینیم ۶۰۶۱، کانال $2.188\\ \\mathrm{mm}$، عرض آزاد $66.4\\ \\mathrm{mm}$ و آب "
            "$998\\ \\mathrm{kg/m^3}$ حساب کنید. نسبت آن به $2.97\\ \\mathrm{m/s}$ چقدر است؟")
    ans = ("$V_c=$" + mq(vc, ".2f", "m/s") + "، نسبت " + mq(vc / 2.97, ".2f") + ".")
    return Exercise(2, text, ans)


def ex_amplify():
    text = ("با @eq-ch20-stiff-ratio، در چه نسبتی از $v/V_c$ خیز آغازین صفحه دو برابر و ده برابر می‌شود؟")
    ans = ("دو برابر در $v/V_c=$" + mq(math.sqrt(0.5), ".4f") + "؛ ده برابر در " + mq(math.sqrt(0.9), ".4f") + ".")
    return Exercise(1, text, ans)


def ex_freq():
    al = c.reg("hyd20.al6061")
    d = m.flexural_rigidity(al["E_GPa"] * 1e9, c.T_PLATE, al["nu"])
    m_pl = float(c.reg("hrr_safety13.meat_density_leu")) * 1e3 * c.T_MEAT + al["rho"] * 2 * c.T_CLAD
    f = m.plate_frequency(d, m_pl, 0.0765)
    text = ("اگر عرض آزاد صفحه رآکتور همایون $76.5\\ \\mathrm{mm}$ بود (ده میلی‌متر بیشتر)، بسامد نخست در هوا چقدر می‌شد؟ نسبت آن به مقدار اسمی را با نمای "
            "منفی دو در @eq-ch20-beam-freq مقایسه کنید.")
    f0 = m.plate_frequency(d, m_pl, c.WIDTH)
    ans = (mq(f, ".1f", "Hz") + "؛ نسبت " + mq(f / f0, ".4f") + " $=(66.5/76.5)^2=$" + mq((66.5 / 76.5) ** 2, ".4f") + ".")
    return Exercise(1, text, ans)


def ex_pressure():
    v = 2.0
    dh = m.slot_dh(c.WIDTH, c.GAP)
    f = m.f_channel(m.reynolds(WM["rho"], v, dh, WM["mu"]), c.GAP / c.WIDTH)
    grad = f / dh * m.dyn(WM["rho"], v) - WM["rho"] * m.G
    text = ("دبی قلب کم شده و سرعت کانال درونی رآکتور همایون به $2\\ \\mathrm{m/s}$ رسیده است. جریان هنوز رو به پایین است. شیب خالص فشار (اثر اصطکاک منهای اثر وزن آب) در طول کانال چقدر است و "
            "فشار در جهت جریان کم می‌شود یا زیاد؟")
    ans = ("$f=$" + mq(f, ".5f") + "؛ شیب خالص " + mq(grad, ".0f", "Pa/m") + "؛ "
           + ("فشار هنوز در جهت جریان کم می‌شود." if grad > 0 else "فشار در جهت جریان زیاد می‌شود."))
    return Exercise(3, text, ans)


def ex_design_bypass():
    text = ("(درس تکمیلی) برای یک جایگاه تابش تازه در قلب رآکتور همایون، $10\\ \\mathrm{m^3/h}$ آب لازم است. با شبکه آموزشی فصل، قطر روزنه‌ای را که "
            "این دبی را در اختلاف فشار اسمی قلب می‌دهد پیدا کنید، اثر آن را بر سرعت کانال‌های سوخت برآورد کنید، و توضیح دهید چرا یک روزنه را "
            "برمی‌گزینید، نه یک درز. سهم این روزنه در دبی بسیار کم چه می‌شود؟")
    dp = c.core()["dp"]
    a = 10.0 / 3600.0 / (0.63 * math.sqrt(2 * dp / WM["rho"]))
    d = math.sqrt(4 * a / math.pi)
    ans = ("معیارهای یک پاسخ کامل: (۱) با @eq-ch20-orifice-flow در اختلاف فشار " + mq(dp / 1e3, ".2f", "kPa") + "، قطر حدود " + mq(d * 1e3, ".1f", "mm")
           + "؛ (۲) دبی کل ثابت، پس سرعت کانال‌ها تقریباً به نسبت $1-10/1000$ کم می‌شود (حدود یک درصد) و افت قلب کمی پایین می‌آید؛ (۳) روزنه به لقی و "
           "گران‌روی حساس نیست و پیش‌بینی‌پذیرتر است؛ (۴) در دبی‌های کم سهم روزنه بالا می‌رود (@sec-ch20-f)؛ (۵) نیاز به آزمون و عدم قطعیت $C_c$.")
    return Exercise(4, text, ans, design=True)


def ex_design_handover():
    text = ("فصل @sec-ch21 می‌خواهد دمای «بدترین کانال سوخت» قلب رآکتور همایون را حساب کند. با نتیجه‌های این فصل، یک «حالت مرجع» و "
            "دو یا سه حالت جایگزین برای سرعت کانال تعریف کنید (جای پره‌های جاذب، کنارگذر، رواداری)، برای هر کدام سرعت و نسبت دبی آن به دبی کانال اسمی را بدهید، و بگویید کدام "
            "را تحویل می‌دهید و چرا.")
    ans = ("معیارها: (۱) حالت مرجع @exm-ch20-handover ($3.064$ و $2.886\\ \\mathrm{m/s}$)؛ (۲) پره‌های جاذب درون شکاف (کانال کنترل $3.241$)، بدون کنارگذر "
           "($3.136$)، کانالی با فاصله دو صفحه $0.10\\ \\mathrm{mm}$ کمتر (نسبت سرعت $0.971$، نسبت دبی $0.927$)؛ (۳) برای بدترین کانال، ترکیب کمترین سرعت نوع مجموعه با ضریب رواداری؛ "
           "(۴) مبنای هر عدد و موارد باز (هندسه بیرونی، اتصالات) گفته شود؛ (۵) ترکیب ضریب‌ها کار فصل @sec-ch21 است، نه کار این فصل.")
    return Exercise(4, text, ans, design=True)


def ex_mc():
    text = ("فرض کنید سازنده دو رده رواداری پیشنهاد کند: انحراف معیار فاصله دو صفحه $0.05$ یا $0.025\\ \\mathrm{mm}$ (دومی گران‌تر است). با روش خطی "
            "@sec-ch20-i-propagation، برای هر دو، مقداری از ضریب افزایش دما را بدهید که ۹۵ درصد کانال‌ها زیر آن‌اند و بگویید این تفاوت برای دمای گرم‌ترین کانال چه اهمیتی "
            "دارد و چه اطلاعات دیگری برای تصمیم لازم است.")
    k = 0.64
    vals = [1 + 1.645 * (1 + k) * s / 2.23 for s in (0.05, 0.025)]
    ans = ("با نمای $0.64$ برای سرعت: " + mq(vals[0], ".4f") + " و " + mq(vals[1], ".4f")
           + "؛ معیارها: تبدیل به دما با فصل @sec-ch21، بدترین کانال در میان صدها کانال، هزینه و قابلیت اندازه‌گیری، و این‌که "
           "انتخاب رواداری تصمیم طراحی سوخت است، بیرون از این کتاب.")
    return Exercise(5, text, ans, design=True)


if __name__ == "__main__":
    exs = [ex_dh(), ex_laminar(), ex_borda(), ex_amplify(), ex_freq(),
           ex_colebrook(), ex_split(), ex_leak(), ex_beam(), ex_miller(),
           ex_narrow208(), ex_pressure(), ex_design_bypass(), ex_design_handover(), ex_mc()]
    for e in exs:
        e.text = e.text.replace("$$", "")
        e.answer = e.answer.replace("$$", "")
    write(20, "هیدرولیک مجموعه‌های سوخت صفحه‌ای",
          "تمرین‌ها از ساده به باز مرتب شده‌اند. داده‌های قلب در @sec-ch20-v1-data هستند و هر عدد دیگری که در صورت تمرین آمده فرض آموزشی است. برای دمای میانگین قلب، $\\varrho=991.31\\ \\mathrm{kg/m^3}$ و $\\mu=6.261\\times10^{-4}\\ \\mathrm{Pa\\,s}$ و برای آب $38$ درجه $992.97$ و $6.793\\times10^{-4}$ بگذارید. پاسخ‌ها در پیوست @sec-app-g هستند.",
          exs, [])
    # label for the answers (D-005): one line at the head of the Appendix G part
    import os
    from homayoun.report import ROOT
    gp = os.path.join(ROOT, "appendices", "G", "_G-ch20.qmd")
    with open(gp, encoding="utf-8") as fh:
        g = fh.read()
    tag = "<!-- GENERATED by companion/ch20/exercises.py; do not edit. -->\n\n"
    note = "همه عددهای پاسخ‌های این بخش نتیجه آموزشی‌اند، نه مقدار طراحی.\n\n"
    if note not in g:
        g = g.replace(tag, tag + note, 1)
    with open(gp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(g)
