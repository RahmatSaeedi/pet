"""Chapter 23 exercises and answers (D-006). Every number below is computed.

Inputs are evaluated data through common, the chapter's model functions, or
illustrative values stated in the exercise text as «مقدار فرضی آموزشی». The
«بررسی درک» answers live in the chapter summary, so no self-check block.

    python companion/ch23/exercises.py
"""
from __future__ import annotations

import contextlib
import io
import math

from common import atomic_weight, data, mass_excess, model, photon_at, prop, s_n
import capsule
from homayoun.exercises import Exercise, write
from l_source import sources

FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")


def m(x, spec=".3f", unit=""):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        s = a + r"\times10^{" + str(int(b)) + "}"
    return "$" + s + (r"\ " + unit if unit else "") + "$"


def ex_sn():
    sn = s_n("Fe-56")
    text = ("با اضافه جرم‌های [AME2020]{.ltr} (پیوست @sec-app-c)، انرژی جدایی نوترون $^{57}\\mathrm{Fe}$ را "
            "حساب کنید. اگر در یک بازتابنده فولادی $0.05$ نوترون به ازای هر شکافت در آهن گیراندازی شود "
            "(مقدار فرضی آموزشی)، ترازنامه فوتون هر شکافت چند مگاالکترون‌ولت بیشتر می‌شود؟")
    ans = ("$S_n=\\Delta(^{56}\\mathrm{Fe})+\\Delta(n)-\\Delta(^{57}\\mathrm{Fe})=$ " + m(sn, ".4f", r"\mathrm{MeV}")
           + "؛ افزایش $0.05\\times S_n=$ " + m(0.05 * sn, ".3f", r"\mathrm{MeV}")
           + " (درس @sec-ch23-b-capture).")
    return Exercise(1, text, ans)


def ex_concept():
    text = ("**پرسش مفهومی.** درست یا نادرست؟ هر کدام را در دو جمله توضیح دهید: (الف) «گرمایش گامای "
            "یک هدف با شار نوترون حرارتی جایگاهش متناسب است.» (ب) «ضریب تضعیف $\\mu/\\rho$ برای حساب "
            "گرمایش کافی است.» (پ) «دو برابر کردن سرعت آب دمای مرکز یک هدف اکسیدی را نصف می‌کند.» "
            "(ت) «دمای ذوب ماده هدف حد مجاز دمای آن است.»")
    ans = ("(الف) نادرست؛ گرمایش با چشمه فوتون (چگالی شکافت و گیراندازی) در ده‌ها سانتی‌متر پیرامون "
           "متناسب است، و تله بیشترین شار و کمتر از قلب گرمایش دارد (درس @sec-ch23-c-trap). (ب) نادرست؛ "
           "$\\mu_\\mathrm{en}/\\rho$ لازم است، در آب و $1.25\\ \\mathrm{MeV}$ کمتر از نصف (درس @sec-ch23-c-deposit). "
           "(پ) نادرست؛ فقط افت لایه مرزی کم می‌شود؛ در کپسول نمونه، از دو به چهار متر بر ثانیه، حدود دو درجه (درس @sec-ch23-g-convection). "
           "(ت) نادرست؛ ویژگی ماده است و دمای مجاز را بازنگری ایمنی آزمایش تعیین می‌کند (درس "
           "@sec-ch23-i-properties).")
    return Exercise(1, text, ans)


def ex_psi():
    phi, e = 2.0e13, 2.0
    mw = photon_at("water", e)
    mal = photon_at("Al", e)
    q_w = model.heating_from_energy_flux(phi * e, mw)
    q_a = model.heating_from_energy_flux(phi * e, mal)
    text = ("میدانی از فوتون‌های $2\\ \\mathrm{MeV}$ با شار $2\\times10^{13}\\ \\mathrm{cm^{-2}\\,s^{-1}}$ (مقدار فرضی "
            "آموزشی). گرمایش آب و آلومینیم را با ضریب‌های [NIST]{.ltr} پیوست @sec-app-c بدهید و نسبت آن دو را "
            "با نسبت $Z/A$ مقایسه کنید.")
    ans = ("آب " + m(q_w, ".4f", r"\mathrm{W/g}") + "، آلومینیم " + m(q_a, ".4f", r"\mathrm{W/g}")
           + "؛ نسبت " + m(q_a / q_w, ".3f") + " در برابر $0.4818/0.5551=0.868$؛ در $2\\ \\mathrm{MeV}$ "
           "کامپتون غالب است (@eq-ch23-q-psi).")
    return Exercise(2, text, ans)


def ex_mixture():
    w = model.compound_mass_fractions({"Mo": 1, "O": 3}, {"Mo": atomic_weight("Mo"), "O": atomic_weight("O")})
    vals = {e: w["Mo"] * photon_at("Mo", e) + w["O"] * photon_at("O", e) for e in (0.5, 1.25)}
    text = ("با قاعده آمیزه (@eq-ch23-mixture)، $\\mu_\\mathrm{en}/\\rho$ اکسید مولیبدن را در $0.5$ و "
            "$1.25\\ \\mathrm{MeV}$ بسازید و نسبت آن را به آب در هر دو انرژی بدهید. چرا این نسبت در "
            "$0.5\\ \\mathrm{MeV}$ بزرگ‌تر است؟")
    ans = ("کسرهای جرمی مولیبدن " + m(w["Mo"], ".4f") + " و اکسیژن " + m(w["O"], ".4f") + "؛ "
           + m(vals[0.5], ".5f", r"\mathrm{cm^2/g}") + " و " + m(vals[1.25], ".5f", r"\mathrm{cm^2/g}")
           + "؛ نسبت به آب " + m(vals[0.5] / photon_at("water", 0.5), ".3f") + " و "
           + m(vals[1.25] / photon_at("water", 1.25), ".3f")
           + "؛ در انرژی کمتر، سهم فوتوالکتریک مولیبدن ($\\propto Z^4$ تا $Z^5$) بیشتر است.")
    return Exercise(2, text, ans)


def ex_equilibrium():
    from l_capture import budget
    b = budget()
    p, v, rho = 5.0e6, 93555.0, 2.140
    s_ph = b["photons"] / b["total"]
    q = s_ph * p / v / rho
    text = ("اگر همایون با توان $5\\ \\mathrm{MW}$ کار کند و همه چیز دیگر همان بماند، گرمایش میانگین آمیزه "
            "قلب را با @eq-ch23-equilibrium حساب کنید. چرا این رابطه برای مرکز تله، بدون ضریب هندسی، "
            "درست نیست؟")
    ans = ("$q=" + format(s_ph, ".4f") + "\\times(5\\times10^6/93\\,555)/2.140=$ " + m(q, ".3f", r"\mathrm{W/g}")
           + " (کران بالا در محیط بی‌نهایت)"
           + "؛ تله چشمه ندارد و ضریب هندسی @eq-ch23-G لازم است (درس @sec-ch23-c-trap).")
    return Exercise(2, text, ans)


def ex_sphere():
    mu = 0.02944
    out = [(a, model.sphere_hole_factor(mu, a)) for a in (2.0, 4.456, 8.9)]
    text = ("با @eq-ch23-sphere و $\\mu_a=0.02944\\ \\mathrm{cm^{-1}}$ (آب در $1.25\\ \\mathrm{MeV}$)، ضریب "
            "هندسی مرکز حفره‌های کروی پر از آب به شعاع $2$، $4.456$ و $8.9\\ \\mathrm{cm}$ را بدهید. طول جذب "
            "$1/\\mu_a$ چقدر است و چرا ضریب‌ها به یک نزدیک‌اند؟")
    ans = "؛ ".join(f"$a_\\mathrm h={a}$: " + m(g, ".4f") for a, g in out) + "؛ طول جذب " \
        + m(1 / mu, ".1f", r"\mathrm{cm}") + "، بسیار بزرگ‌تر از شعاع‌ها."
    return Exercise(2, text, ans)


def ex_solid():
    q3, r, k = 2.0e7, 0.005, 1.5
    dt = model.solid_cylinder_dt(q3, r, k)
    q1 = model.linear_heat_rate(q3, r)
    text = ("ستونی به شعاع $5\\ \\mathrm{mm}$ با $q'''=2\\times10^7\\ \\mathrm{W/m^3}$ و $\\kappa=1.5\\ \\mathrm{W/(m\\,K)}$ "
            "(مقدار فرضی آموزشی). توان خطی، افت مرکز تا سطح و دمای میانگین نسبت به سطح را بدهید.")
    ans = ("$q'=$ " + m(q1, ".1f", r"\mathrm{W/m}") + "؛ $\\Delta T_\\mathrm c=$ " + m(dt, ".2f", r"\mathrm K")
           + "؛ میانگین " + m(dt / 2, ".2f", r"\mathrm K") + " بالای سطح (@eq-ch23-solid).")
    return Exercise(3, text, ans)


def ex_wall():
    r1, r2, k, q1 = 0.00605, 0.00805, 167.0, 1729.0
    dt = q1 * model.shell_resistance(r1, r2, k)
    thin = q1 * (r2 - r1) / (2 * math.pi * r1 * k)
    thin_m = q1 * (r2 - r1) / (2 * math.pi * 0.5 * (r1 + r2) * k)
    text = ("دیواره آلومینیمی کپسول را دو میلی‌متری کنید ($r_1=6.05$، $r_2=8.05\\ \\mathrm{mm}$). افت دمای آن را "
            "برای $q'=1729\\ \\mathrm{W/m}$ با @eq-ch23-shell و با تقریب دیواره نازک (یک بار با شعاع درونی و یک بار "
            "با شعاع میانگین در سطح $2\\pi rL$) بدهید (بدون چشمه دیواره).")
    ans = ("دقیق " + m(dt, ".4f", r"\mathrm K") + "، نازک با شعاع درونی " + m(thin, ".4f", r"\mathrm K")
           + " و با شعاع میانگین " + m(thin_m, ".4f", r"\mathrm K")
           + "؛ شعاع میانگین تقریب بهتری است؛ همه ناچیز در برابر شکاف و درون هدف.")
    return Exercise(3, text, ans)


def ex_gap():
    kg, t = 0.19037, 400.0
    g = model.jump_distance(kg, t, 2.0e5, 0.0040026, 0.30)
    h1 = model.h_gas(kg, 30e-6, g, g)
    g1 = model.jump_distance(kg, t, 1.0e5, 0.0040026, 0.30)
    h0 = model.h_gas(kg, 30e-6, g1, g1)
    text = ("شکاف هلیمی $30\\ \\mu\\mathrm m$ در $400\\ \\mathrm K$ ($\\kappa_\\mathrm g=0.1904$، $a=0.3$). فاصله پرش و "
            "$h_\\mathrm{gas}$ را در فشار پرکردن یک و دو بار حساب کنید (@eq-ch23-jump، @eq-ch23-hgas).")
    ans = ("یک بار: $g=$ " + m(g1 * 1e6, ".3f", r"\mu\mathrm m") + "، $h=$ " + m(h0, ".0f", r"\mathrm{W/(m^2\,K)}")
           + "؛ دو بار: $g=$ " + m(g * 1e6, ".3f", r"\mu\mathrm m") + "، $h=$ " + m(h1, ".0f", r"\mathrm{W/(m^2\,K)}")
           + "؛ $g\\propto1/p$ و $\\kappa_\\mathrm g$ تقریباً مستقل از فشار است.")
    return Exercise(3, text, ans)


def ex_db():
    w_rho, mu, cp, k = 992.25, 6.5274e-4, 4179.2, 0.62852
    rows = []
    for v in (1.5, 3.0):
        h, re, pr, nu = model.h_convection(w_rho, v, 0.004, mu, cp, k)
        rows.append((v, re, h))
    text = ("حلقه‌ای از آب به ضخامت دو میلی‌متر ($D_h=4\\ \\mathrm{mm}$) در $40$ درجه. $\\mathrm{Re}$ و $h$ را برای $1.5$ و "
            "$3\\ \\mathrm{m/s}$ با @eq-ch23-db حساب کنید و نسبت $h$ ها را با $2^{0.8}$ مقایسه کنید.")
    ans = "؛ ".join(f"$v={v}$: $\\mathrm{{Re}}=$ " + m(re, ".0f") + "، $h=$ " + m(h, ".0f", r"\mathrm{W/(m^2\,K)}")
                    for v, re, h in rows) + "؛ نسبت " + m(rows[1][2] / rows[0][2], ".3f") \
        + " در برابر $2^{0.8}=1.741$. در $1.5\\ \\mathrm{m/s}$ عدد رینولدز کمتر از حدود ده هزار، مرز دامنه رابطه دیتوس–بولتر است و $h$ آن سطر را باید نشانه روند خواند."
    return Exercise(3, text, ans)


def ex_chain(src):
    c = capsule.chain("TeO2", src=src, gas="N2")
    h_g = c["q1"] / (2 * math.pi * c["r_t"] * (c["t_s"] - c["t_wi"]))
    t_gap = 0.5 * (c["t_s"] + c["t_wi"])
    k_n2 = capsule.gas_k("N2", t_gap + 273.15)
    text = ("کپسول اکسید تلوریم درس @sec-ch23-g-chain را به جای هلیم با نیتروژن پر می‌کنیم (نزدیک به هوا؛ "
            "شکاف $50\\ \\mu\\mathrm m$، $2\\ \\mathrm{m/s}$). زنجیره دما را مانند زنجیره آرگون با دست بسازید: "
            "رسانندگی نیتروژن و فاصله پرش را در دمای میانگین شکاف به کار ببرید (@tbl-ch23-gases آن‌ها را در $500\\ \\mathrm K$ می‌دهد)، با یک حدس برای دمای سطح هدف "
            "شروع کنید و یک بار تکرار کنید، و دمای سطح هدف و مرکز را با خروجی برنامه مقایسه کنید.")
    ans = ("$q'=$ " + m(c["q1"], ".1f", r"\mathrm{W/m}") + "؛ دیواره بیرونی " + m(c["t_wo"], ".2f", r"^\circ\mathrm C")
           + "، درونی " + m(c["t_wi"], ".2f", r"^\circ\mathrm C") + "؛ دمای میانگین شکاف " + m(t_gap, ".1f", r"^\circ\mathrm C")
           + "، رسانندگی نیتروژن آن‌جا " + m(k_n2, ".4f", r"\mathrm{W/(m\,K)}")
           + " و رسانایی شکاف (با تابش) " + m(h_g, ".0f", r"\mathrm{W/(m^2\,K)}")
           + "؛ سطح هدف " + m(c["t_s"], ".1f", r"^\circ\mathrm C")
           + "، مرکز " + m(c["t_c"], ".1f", r"^\circ\mathrm C") + " (@eq-ch23-chain)؛ میان هلیم و آرگون، چون رسانندگی نیتروژن میان آن دو است.")
    return Exercise(4, text, ans)


def ex_adiabatic(src):
    cp = prop("Cu", "cp_298")
    q = src["targets"]["Cu"]["q"]
    q_te = src["targets"]["TeO2"]["q"] / float(data.reg("ch23.target_props")["TeO2"]["cp_J_gK"])
    text = ("کپسول مس آموزشی ($q=" + format(q, ".3f") + "\\ \\mathrm{W/g}$) در توان کامل همه خنک‌سازی‌اش را از دست می‌دهد. آهنگ گرم شدن "
            "بی‌دررو و زمان افزایش $500\\ \\mathrm K$ را بدهید و با اکسید تلوریم ($" + format(q_te, ".2f")
            + "\\ \\mathrm{K/s}$) مقایسه کنید.")
    r = model.adiabatic_rate(q, cp)
    ans = ("$c_p=$ " + m(cp, ".3f", r"\mathrm{J/(g\,K)}") + "؛ آهنگ " + m(r, ".2f", r"\mathrm{K/s}") + "؛ "
           + m(500 / r, ".0f", r"\mathrm s") + "؛ مس با گرمای ویژه کمتر تندتر گرم می‌شود اما مقاومت رسانشی درونی ناچیزی دارد (تقریباً هم‌دماست).")
    return Exercise(4, text, ans)


def ex_uT(src):
    from l_screening import sensitivities
    ss = sensitivities("TeO2", src)
    keys = ["q", "hgap", "h", "kappa", "tb"]
    s = [ss["S"][k]["t_c"] for k in keys]
    u = [0.20, 0.40, 0.15, 0.25, 2.0]
    ut = model.linear_uncertainty(s, u)
    tc = ss["base"]["t_c"]
    text = ("اگر عدم قطعیت گرمایش گاما با اندازه‌گیری به $20$ درصد برسد، $u_T$ مرکز کپسول تلوریم و شاخص "
            "غربالگری تا $733\\ ^\\circ\\mathrm C$ چه می‌شوند؟ (حساسیت‌ها از درس @sec-ch23-i-screening.)")
    ans = ("$u_T=$ " + m(ut, ".1f", r"\mathrm K") + "؛ شاخص " + m((733 - tc) / ut, ".1f")
           + "؛ حالا گرمایش و رسانندگی پودر دو سهم تقریباً برابر در $u_T$ دارند ("
           + m(s[0] * u[0], ".1f", r"\mathrm K") + " و " + m(abs(s[3]) * u[3], ".1f", r"\mathrm K") + ").")
    return Exercise(4, text, ans)


def ex_design_capsule():
    text = ("**طراحی باز.** پردیس می‌خواهد در هر تابش هشتاد گرم اکسید تلوریم را در تله شار بگذارد. با ابزارهای فصل، "
            "دو یا سه چیدمان (یک ستون پهن، چند ستون باریک، هدف حلقوی) را مقایسه کنید: توان خطی، دمای مرکز با "
            "هلیم و آرگون، حساسیت به گرمایش و رسانندگی پودر، و اثر بر ارزش واکنش‌پذیری (فصل @sec-ch11). "
            "پرسش‌هایی را که بازنگری ایمنی باید پاسخ دهد فهرست کنید. (حد یا معیار پذیرش خواسته نمی‌شود.)")
    ans = ("معیار پاسخ کامل: (۱) $q'$ با $R^2$؛ ستون‌های باریک یا حلقه افت درون هدف را کم می‌کنند (@eq-ch23-solid-lin، "
           "هدف حلقوی در درس @sec-ch23-e-layers)؛ (۲) گاز شکاف هلیم (مثال @exm-ch23-we2)؛ (۳) جدول غربالگری با "
           "عدم قطعیت (@tbl-ch23-screening) برای هر گزینه؛ (۴) ارزش هدف با جرم تقریباً خطی (فصل @sec-ch11)؛ (۵) "
           "فهرست خرابی‌ها از @tbl-ch23-faults.")
    return Exercise(5, text, ans, design=True)


def ex_design_measure():
    text = ("**طراحی باز.** گرمایش گامای جایگاه‌های همایون را سند محک منتشر نکرده است [داده نیازمند تأیید]. یک برنامه مفهومی برای جایگزین کردن برآورد "
            "مدلی این فصل با عدد اندازه‌گیری‌شده پیشنهاد کنید: کدام جایگاه‌ها، کدام مواد گرماسنج، چگونه به "
            "مواد هدف تبدیل شود، و هدف عدم قطعیت. هر انتخاب را با عددی از فصل توجیه کنید.")
    ans = ("معیار پاسخ کامل: (۱) گرماسنج یا دماسنج گامایی (درس @sec-ch18-f-gamma) در مرکز تله و یک جایگاه درون قلب؛ "
           "(۲) گرماسنج تفاضلی با دو ماده (آلومینیم و یک ماده سنگین) برای سنجیدن طیف، چون نسبت گرمایش مواد به طیف "
           "حساس است (درس @sec-ch23-c-materials، حدود ده درصد)؛ (۳) تبدیل با @eq-ch23-convert؛ (۴) جدا کردن سهم "
           "نوترونی در مواد هیدروژن‌دار (درس @sec-ch23-d-neutron)؛ (۵) هدف عدم قطعیت از غربالگری: گرمایش "
           "بزرگ‌ترین سهم $u_T$ است.")
    return Exercise(5, text, ans, design=True)


def build():
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    return [ex_sn(), ex_concept(), ex_psi(), ex_mixture(), ex_equilibrium(), ex_sphere(),
            ex_solid(), ex_wall(), ex_gap(), ex_db(), ex_chain(src), ex_adiabatic(src), ex_uT(src),
            ex_design_capsule(), ex_design_measure()]


if __name__ == "__main__":
    ex = build()
    write(23, "گرمایش گاما و خنک‌سازی هدف‌های پرتودهی",
          "پانزده تمرین زیر در پنج سطح مرتب شده‌اند. تمرین‌های «طراحی باز» یک پاسخ یکتا ندارند؛ معیار پاسخ "
          "کامل آن‌ها در پیوست @sec-app-g آمده است. داده‌ها از پیوست‌های @sec-app-c و @sec-app-d خوانده "
          "می‌شوند؛ هر ورودی که با «مقدار فرضی آموزشی» آمده فقط برای تمرین است. هیچ تمرینی حد، معیار پذیرش یا "
          "روند اجرایی نمی‌خواهد. همه پاسخ‌های عددی نتیجه آموزشی‌اند، نه مقدار طراحی.",
          ex, [])
