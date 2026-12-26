"""Chapter 19 exercises and answers (D-006). Every number below is computed.

Inputs are register values (benchmark data, tag b) or teaching values stated in
the exercise text. The answers of the self-checks live in the chapter summary,
so no self-check block is written. LaTeX only in raw strings.

    python companion/ch19/exercises.py
"""
from __future__ import annotations

import math

from c19 import R, model, plate, channel, ch15, k_oxide, delta_axial, fission, ch06
from c19 import fission_density_ch24, core_energy
from homayoun.exercises import Exercise, write


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".3f", unit=""):
    return "$" + num(x, spec) + (r"\ \mathrm{" + unit + "}" if unit else "") + "$"


P = plate()
CHN = channel()  # h from Ch 21, flow from Ch 20 (by name)
Q3 = model.q3_mean(P.P, 1 - P.fd, P.V_meat)
QS = Q3 * P.a
TIN = R("hrr.inlet_temperature")
TB = TIN + CHN["dT"] / 2
HT = P.H + 2 * delta_axial()
FZ = model.chopped_cosine_fz(P.H, HT)
RH, RC, RM = 1 / CHN["h"], P.c / P.kc, P.a / (2 * P.km)


def ex_wall():
    R_glass, R_air = 0.008 / 1.0, 0.012 / 0.026
    q = 20.0 / (R_glass + R_air)
    text = (r"پنجره‌ای دو شیشه دارد، هر کدام $4\ \mathrm{mm}$ با رسانندگی $1.0\ \mathrm{W/(m\,K)}$. میان آن‌ها $12\ \mathrm{mm}$ هوای ساکن با رسانندگی "
            r"$0.026$ است. اختلاف دمای دو رویه بیرونی $20\ \mathrm K$ است و تابش را کنار می‌گذاریم. شار گرما چقدر است و چه سهمی از اختلاف دما در هواست؟")
    ans = ("شار گرما " + mq(q, ".1f", r"W/m^2") + " و سهم هوا " + mq(R_air / (R_glass + R_air), ".2f")
           + ". این همان جمع مقاومت‌های صفحه سوخت است، بدون چشمه. این‌جا هم لایه سیال بیشتر اختلاف دما را می‌گیرد.")
    return Exercise(1, text, ans)


def ex_bases():
    q_cell = 150.0
    ratio = P.V_meat * 1e6 / (25 * 7.7 * 8.1 * 60.0)
    text = (r"یک برنامه محاسبه قلب، برای گرهی درون یک مجموعه، چگالی توان $150\ \mathrm{W/cm^3}$ را گزارش می‌کند. پایه آن خانه شبکه "
            r"$7.7\times8.1\ \mathrm{cm}$ است. چگالی گرمای مغز و شار گرمای دیواره در آن گره چقدر است؟ از نسبت میانگین قلب استفاده کنید و همه توان را در صفحه بگیرید.")
    q_m = q_cell / ratio
    ans = ("نسبت حجم مغز به خانه شبکه " + mq(ratio, ".4f") + " است. پس چگالی گرمای مغز " + mq(q_m, ".0f", r"W/cm^3")
           + r" و شار گرما $q'''a=" + num(q_m * 0.0255, ".1f") + r"\ \mathrm{W/cm^2}$ است.")
    return Exercise(1, text, ans)


def ex_shares():
    comp, sf, sg = fission()
    ec = core_energy()
    lo, hi = comp["EFR"] / ec, 1 - (comp["ENP"] + comp["END"]) / ec
    q_lo, q_hi = lo * P.P / P.area, hi * P.P / P.area
    text = ("شار گرمای میانگین دیواره قلب محک را برای دو کران سهم نهشت انرژی در صفحه، $0.85$ و $0.976$، (@sec-ch19-b-energy) حساب کنید. "
            "هر کدام چند درصد با مقدار فرض محک فرق دارد؟ دمای آب خروجی کانال در این دو حالت چه تغییری می‌کند؟")
    ans = (mq(q_lo * 1e-4, ".2f") + " و " + mq(q_hi * 1e-4, ".2f", r"W/cm^2") + "، در برابر " + mq(QS * 1e-4, ".2f")
           + "؛ یعنی " + mq((q_lo / QS - 1) * 100, "+.1f") + " و " + mq((q_hi / QS - 1) * 100, "+.1f")
           + " درصد نسبت به مقدار محک. دمای خروجی تقریباً تغییر نمی‌کند، چون تقریباً همه توان در هر حال به آب کانال می‌رسد.")
    return Exercise(1, text, ans)


def ex_thick():
    a2 = 2 * P.a
    d_q3 = Q3 * a2 ** 2 / (2 * P.km)
    d_qs = QS * a2 / (2 * P.km)
    text = ("مغز صفحه میانگین را دو برابر ضخیم‌تر می‌سازیم. اختلاف دمای درون مغز را در دو حالت حساب کنید: "
            "اول، چگالی گرما ثابت بماند. دوم، توان هر صفحه ثابت بماند. کدام حالت به قلبی با همان توان کل تعلق دارد؟")
    ans = ("حالت اول " + mq(d_q3, ".2f", "K") + "، چهار برابر مقدار اولیه. حالت دوم " + mq(d_qs, ".2f", "K")
           + "، دو برابر. قلب با همان توان کل، حالت دوم است. در حالت اول توان هم دو برابر شده است.")
    return Exercise(2, text, ans)


def ex_dry():
    x = P.kc * RH * 1e3
    text = ("یک مهندس می‌گوید: «غلاف را نازک‌تر کنیم تا سوخت خنک‌تر شود.» در شار گرمای میانگین، با نصف شدن ضخامت غلاف دمای مرکز چقدر کم "
            "می‌شود؟ چه ضخامتی از آلومینیم همان مقاومت لایه مرزی آب را دارد؟")
    ans = ("فقط " + mq(QS * RC / 2, ".2f", "K") + ". ضخامت هم‌ارز " + mq(x, ".1f", "mm")
           + " است، بیش از بیست برابر غلاف. نازک کردن غلاف راه خنک کردن این سوخت نیست.")
    return Exercise(2, text, ans)


def ex_asym():
    RL = RC + RH
    RR = RC + 2 * RH
    res = model.asym(Q3, P.a, P.km, RL, RR, TB, TB)
    text = ("ضریب انتقال گرما در یک طرف صفحه میانگین نصف طرف دیگر است و دمای آب دو طرف برابر است. "
            "جای صفحه بی‌دررو، سهم گرمای طرف ضعیف و دمای بیشینه مغز را حساب کنید.")
    ans = (r"$x_0/a=" + num(res["x0"] / P.a, ".3f") + "$ به سوی طرف ضعیف، سهم آن " + mq(res["share_R"], ".3f")
           + "، و دمای بیشینه " + mq(res["Tmax"], ".1f") + " درجه سلسیوس.")
    return Exercise(2, text, ans)


def ex_fin():
    m1 = model.fin_m(CHN["h"], P.kc, 2 * (P.a + P.c))
    m2 = model.fin_m(2 * CHN["h"], P.kc, 2 * (P.a + P.c))
    text = (r"(درس تکمیلی) فاصله $1/m$ را برای نوار بدون سوخت لبه صفحه، یک بار با $h$ اصلی و یک بار با $h$ دو برابر حساب کنید. "
            r"در کدام حالت نوک نوار $1.75$ میلی‌متری خنک‌تر است؟")
    ans = (mq(1e3 / m1, ".2f") + " و " + mq(1e3 / m2, ".2f", "mm") + ". با $h$ بزرگ‌تر، طول نوار نسبت به $1/m$ بیشتر است: $mb$ از "
           + mq(m1 * 1.75e-3, ".2f") + " به " + mq(m2 * 1.75e-3, ".2f") + " می‌رسد، و نوک به دمای آب نزدیک‌تر می‌شود.")
    return Exercise(2, text, ans)


def ex_biot():
    lam = model.biot_roots(1.0, 1)[0]
    approx = math.sqrt(1.0 * (1 - 1.0 / 3))
    text = (r"اولین ریشه $\lambda\tan\lambda=\mathrm{Bi}$ را برای $\mathrm{Bi}=1$ با آزمون و خطا پیدا کنید و با تقریب "
            r"$\lambda_1^2\approx\mathrm{Bi}\,(1-\mathrm{Bi}/3)$ مقایسه کنید. چرا تقریب این‌جا ضعیف‌تر از صفحه سوخت است؟")
    ans = (r"$\lambda_1=" + num(lam, ".4f") + "$ و تقریب " + mq(approx, ".4f") + "، با خطای " + mq((approx / lam - 1) * 100, "+.1f")
           + r" درصد نسبت به مقدار دقیق. تقریب از بسط برای $\mathrm{Bi}$ کوچک آمده، و در صفحه سوخت $\mathrm{Bi}=0.12$ است.")
    return Exercise(2, text, ans)


def ex_cosine():
    vals = [(d, model.chopped_cosine_fz(P.H, P.H + 2 * d)) for d in (0.05, 0.12)]
    text = (r"ضریب قله محوری را برای $\delta=5$ و $\delta=12\ \mathrm{cm}$ حساب کنید. چرا بازتابنده بهتر این ضریب را به یک نزدیک می‌کند؟")
    ans = " و ".join(mq(f, ".3f") for d, f in vals) \
        + ". نوترون‌هایی که بازتابنده برمی‌گرداند شار لبه‌های سوخت را زیاد می‌کنند، پس بیشینه به میانگین نزدیک‌تر می‌شود."
    return Exercise(2, text, ans)


def ex_smax():
    dT = P.P / CHN["Wcp"]
    q0 = QS * FZ
    s1 = model.s_max(dT, q0, RH, P.H, HT)
    s2 = model.s_max(dT / 0.75, q0, RH, P.H, HT)
    s3 = model.s_max(dT / 0.75, q0, RH / 0.75 ** 0.8, P.H, HT)
    text = (r"دبی آب کانال‌های کنار صفحه میانگین ۲۵ درصد کم می‌شود. جای گرم‌ترین نقطه دیواره را حساب کنید، یک بار با $h$ ثابت و یک بار با "
            r"$h\propto\Omega^{0.8}$. چرا در حالت دوم جای این نقطه بسیار کمتر تغییر می‌کند؟")
    ans = ("از " + mq(s1 * 100, ".1f") + " به " + mq(s2 * 100, ".1f") + " و " + mq(s3 * 100, ".1f", "cm")
           + ". در حالت دوم افت دمای لایه مرزی هم تقریباً به اندازه گرم شدن آب زیاد می‌شود، و جای قله را نسبت این دو تعیین می‌کند.")
    return Exercise(3, text, ans)


def ex_hotplate():
    dT = P.P / CHN["Wcp"]
    frl = 1.25
    Tw = float(model.axial_profile(model.s_max(dT, QS * FZ, RH, P.H, HT), TIN, dT * frl, QS * frl * FZ, RH, P.H, HT))
    Rt = RH + RC + RM
    sm = model.s_max(dT, QS * FZ, Rt, P.H, HT)
    Tm = float(model.axial_profile(sm, TIN, dT * frl, QS * frl * FZ, Rt, P.H, HT))
    text = (r"برای صفحه‌ای با $F_\mathrm{RL}=1.25$ و همان توزیع محوری، بیشینه دمای دیواره و مرکز مغز را حساب کنید. "
            "فقط از جواب‌های صفحه میانگین در @sec-ch19-f-wall استفاده کنید.")
    ans = (r"دیواره $38+1.25\times23.2=" + num(Tw, ".1f") + r"$ و مرکز $38+1.25\times24.55=" + num(Tm, ".1f")
           + r"$ درجه سلسیوس. جای هر دو بیشینه همان جای صفحه میانگین است.")
    return Exercise(3, text, ans)


def ex_oxide():
    kox, sox = k_oxide()
    q = 30.0e4
    x = 0.10 * RH * kox * 1e6
    text = (r"در نقطه‌ای با شار گرمای $30\ \mathrm{W/cm^2}$، لایه اکسید $12\ \mathrm{\mu m}$ ضخامت دارد. اختلاف دمای آن چقدر است؟ "
            "با کدام ضخامت، مقاومت اکسید به یک‌دهم مقاومت لایه مرزی می‌رسد؟ آیا این ضخامت به شار گرما بستگی دارد؟")
    ans = (mq(q * 12e-6 / kox, ".1f", "K") + " و " + mq(x, ".1f", r"\mu m")
           + ". به شار گرما بستگی ندارد، چون دو مقاومت با هم مقایسه می‌شوند.")
    return Exercise(3, text, ans)


def ex_fd():
    comp, sf, sg = fission()
    N = ch06()["N235"]
    fd = model.fission_density(0.30, N, sf, sg)
    c24 = fission_density_ch24()
    f24 = c24["F"] * 0.30 / c24["B"]
    text = (r"چگالی شکافت مغز محک را در سوختگی ۳۰ درصد با @eq-ch19-fission-density حساب کنید، با $N_{235}=" + num(N * 1e24 if N < 1 else N, ".3e")
            + r"\ \mathrm{cm^{-3}}$ و سهم شکافت $" + num(sf / (sf + sg), ".3f") + r"$. مقدار فصل ۲۴ در همین سوختگی $" + num(f24, ".2e")
            + r"$ است. چرا بیشتر است؟")
    ans = ("$" + num(fd, ".2e") + r"\ \mathrm{cm^{-3}}$، و نسبت مقدار فصل ۲۴ به آن " + mq(f24 / fd, ".2f")
           + " است. فصل ۲۴ شکافت پلوتونیم و اورانیم ۲۳۸ را هم می‌شمارد، که مقدار را زیاد می‌کند، و گیراندازی بیشتری برای اورانیم ۲۳۵ دارد، که آن را کمی کم می‌کند.")
    return Exercise(3, text, ans)


def ex_design_test():
    text = ("همکاری برنامه‌ای برای حساب دمای صفحه نوشته است. یک طرح راستی‌آزمایی برای آن بنویسید: "
            "کدام مسئله‌های این فصل را با کدام شبکه‌بندی‌ها حل کند، و چه نتیجه‌ای را قبول می‌کنید؟ سپس بگویید این آزمون‌ها چه چیزی را نمی‌آزمایند.")
    ans = ("پاسخ خوب این‌ها را دارد: صفحه سه‌لایه با جواب دقیق و خطایی که با نصف شدن خانه یک‌چهارم شود؛ سرمایش نامتقارن؛ توزیع کسینوسی با جای قله معلوم؛ "
           "افزایش ناگهانی توان در برابر مُد اول @eq-ch19-modes؛ ترازنامه انرژی در هر حل؛ و بررسی همگرایی شبکه‌بندی برای لبه، که جواب تحلیلی ندارد. "
           "این آزمون‌ها درستی ضریب انتقال گرما، رسانندگی‌ها و توزیع توان را نمی‌آزمایند. آن کار صحه‌گذاری با اندازه‌گیری است.")
    return Exercise(4, text, ans, design=True)


def ex_design_h():
    text = ("این فصل $h=17\\,011\\ \\mathrm{W/(m^2\\,K)}$ را از فصل ۲۱ گرفت. فرض کنید به‌جای آن $18\\,485$ را بگذارید، که با سرعت ساده $3.400$ متر بر ثانیه به دست می‌آید. سه فهرست بنویسید: عددهای این فصل که تغییر می‌کنند، "
            "عددهایی که تغییر نمی‌کنند، و کمیت‌هایی که فقط جای بیشینه دما را نشان می‌دهند و آن‌ها هم تغییر می‌کنند. برای هر فهرست دلیل بیاورید.")
    ans = (r"بدون تغییر: $\bar q'''$، $\bar q''$، سهم نهشت انرژی در صفحه، $F_z$، دمای آب، و مقاومت مغز، غلاف و اکسید. "
           "با تغییر: دمای دیواره و مرکز، سهم لایه مرزی، عدد بیو، ثابت زمانی صفحه و فاصله $1/m$. "
           r"جای بیشینه هم تغییر می‌کند، چون $s^*$ به نسبت گرم شدن آب و افت دمای لایه مرزی بستگی دارد. دلیل همه این‌ها در این است که $h$ در کدام رابطه آمده است.")
    return Exercise(4, text, ans, design=True)


def main():
    exercises = [ex_wall(), ex_bases(), ex_shares(), ex_thick(), ex_dry(), ex_asym(), ex_fin(), ex_biot(),
                 ex_cosine(), ex_smax(), ex_hotplate(), ex_oxide(), ex_fd(), ex_design_test(), ex_design_h()]
    intro = ("تمرین‌ها از ساده به دشوار چیده شده‌اند و دو تمرین آخر جواب یکتا ندارند. "
             "جز جایی که عدد تازه‌ای داده شده، داده‌های قلب محک را به کار ببرید. پاسخ‌ها در پیوست @sec-app-g آمده‌اند.")
    write(19, "تولید گرما و رسانش در سوخت صفحه‌ای", intro, exercises, [])


if __name__ == "__main__":
    main()
