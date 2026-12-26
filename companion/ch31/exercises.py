"""Chapter 31 exercises and answers (D-006). Every answer number is computed.

Inputs are data files, the chapter's model functions, or values stated in the
exercise text as «مقدار فرضی آموزشی». The «بررسی درک» answers live in the
chapter summary, so no self-check block is written here. All answers are in
Persian (the numbers sit in LTR math).

    python companion/ch31/exercises.py
"""
from __future__ import annotations

import math

import common as c
from common import data, load, m
from homayoun.exercises import Exercise, write
import l_d_doping as d
import l_g_alloc as g

m6 = load(6, "model")
inp6 = load(6, "inputs")
lc6 = load(6, "lesson_conventions")


def num(x, spec=".4f"):
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def mq(x, spec=".4f", unit=""):
    return "$" + num(x, spec) + (r"\ " + unit if unit else "") + "$"


def ex_sdc():
    a = c.analyte("Mn-56")
    f = m.sdc(a["lam"], 600.0, 3600.0, 900.0)
    text = (r"منگنز ۵۶ را $600$ ثانیه می‌سازیم، یک ساعت صبر می‌کنیم و $900$ ثانیه می‌شماریم. "
            r"ضریب‌های $S$، $D$ و $C$ را حساب کنید (درس @sec-ch31-c-relative).")
    ans = (r"با $\lambda=" + num(a["lam"], ".4e") + r"\ \mathrm{s^{-1}}$: $S=" + num(f["S"], ".5f")
           + "$، $D=" + num(f["D"], ".5f") + "$ و $C=" + num(f["C"], ".5f") + "$. "
           "$S$ کوچک است، چون تابش فقط " + mq(600.0 * a["lam"] / math.log(2), ".3f")
           + " نیمه‌عمر طول کشیده است. در انتظار، " + mq((1 - f["D"]) * 100, ".1f")
           + " درصد فعالیت پایان تابش کم می‌شود.")
    return Exercise(1, text, ans)


def ex_k0():
    k = c.k0("Mn-56")
    a, au = c.analyte("Mn-56"), c.analyte("Au-198")
    text = (r"ضریب $k_{0,\mathrm{Au}}$ منگنز ۵۶ را برای خط $847$ کیلوالکترون‌ولت از @eq-ch31-k0def بسازید. "
            r"داده‌ها در @tbl-ch31-k0 هستند؛ برای طلا $M=196.967$، $\gamma=0.9562$ و $\sigma_0=98.65$ بارن. "
            r"چرا شار در این ضریب نیست؟ (درس @sec-ch31-c-k0)")
    ans = (r"فراوانی هر دو هدف یک است. پس $k_0=\dfrac{" + num(au["M"], ".3f") + r"\times" + num(a["gam"], ".4f") + r"\times" + num(a["s0"], ".2f")
           + r"}{" + num(a["M"], ".3f") + r"\times" + num(au["gam"], ".4f") + r"\times" + num(au["s0"], ".2f")
           + "}=" + num(k, ".4f") + r"$. منگنز و طلا یک شار دیده‌اند و شار در نسبت دو آهنگ حذف می‌شود. "
           r"اثر شکل طیف در نسبت $(f+Q_{0,\mathrm{Au}})/(f+Q_{0,x})$ مانده است، نه در $k_0$.")
    return Exercise(1, text, ans)


def ex_ntd_fluence():
    s = d.silicon()
    n = d.needed_n(10.0, s["r"]["mobility_cm2_per_Vs"], s["e"])
    fl = d.thermal_fluence(n, s["n30"], s["s0"], 1.0)
    fl100 = d.thermal_fluence(d.needed_n(100.0, s["r"]["mobility_cm2_per_Vs"], s["e"]), s["n30"], s["s0"], 1.0)
    text = (r"سیلیکون نوع n با مقاومت ویژه $10$ اهم‌سانتی‌متر می‌خواهیم. تحرک الکترون را $1350$ "
            r"سانتی‌متر مربع بر ولت‌ثانیه بگیرید. چگالی فسفر و شار انتگرالی حرارتی را حساب کنید. "
            r"گیراندازی اپی‌ترمال را کنار بگذارید (درس @sec-ch31-d-doping).")
    ans = (r"$n_\mathrm P=1/(q\mu\rho)=" + num(n, ".3e") + r"\ \mathrm{cm^{-3}}$. سپس "
           r"$\varphi_\mathrm{th}t=n_\mathrm P/(N_{30}\sigma_0)=" + num(fl, ".3e")
           + r"\ \mathrm{cm^{-2}}$. با همین فرض، برای $100$ اهم‌سانتی‌متر $" + num(fl100, ".3e")
           + r"$ لازم است. مقدار این تمرین ده برابر آن است، چون مقاومت ویژه یک‌دهم است.")
    return Exercise(1, text, ans)


def ex_radio():
    pos = c.position("graphite_row")
    ld, gap = 150.0, 3.0
    text = (r"دهانه لوله باریکه در ردیف گرافیت است، با شار $6.0\times10^{13}$ نوترون بر سانتی‌متر مربع بر ثانیه. "
            r"با $L/D=150$ شار صفحه تصویر و ناتیزی هندسی را حساب کنید. جسم $3$ سانتی‌متر جلوتر از "
            r"آشکارساز است (درس @sec-ch31-e-flux).")
    ans = (r"$\varphi_\mathrm{img}=\varphi_0/[16(L/D)^2]=" + num(pos["phi_th"] * m.inlet_to_image(ld), ".3e")
           + r"\ \mathrm{cm^{-2}\,s^{-1}}$ و $U_\mathrm g=l/(L/D)=" + num(gap / ld * 10, ".3f")
           + r"\ \mathrm{mm}$. شار برآوردی هندسی است: هوا، پنجره و صافی هنوز در حساب نیستند.")
    return Exercise(1, text, ans)


def ex_slope():
    au = c.analyte("Au-198")
    mn = c.analyte("Mn-56")
    qa, qx = m.q0_of(au["s0"], au["i0"]), m.q0_of(mn["s0"], mn["i0"])
    out = []
    for pn in ("graphite_row", "in-core_fuel_avg"):
        pos = c.position(pn)
        out.append((pn, pos["f"], k_slope(pos["f"], qa, qx)))
    text = (r"منگنز را با روش $k_0$ و هم‌پایش‌گر طلا تعیین می‌کنیم. $f$ را پنج درصد بیشتر از مقدار "
            r"واقعی گرفته‌ایم. با شیب لگاریتمی @eq-ch31-slope، خطای کسر جرمی در ردیف گرافیت و درون قلب "
            r"چند درصد است؟ (درس @sec-ch31-c-k0)")
    ans = ("شیب در ردیف گرافیت " + mq(out[0][2], "+.3f") + " و درون قلب "
           + mq(out[1][2], "+.3f") + " است. پس پنج درصد خطای $f$، " + mq(out[0][2] * 5, "+.1f")
           + " و " + mq(out[1][2] * 5, "+.1f") + " درصد خطا در کسر جرمی می‌سازد، به ترتیب در ردیف گرافیت و درون قلب؛ پایه: مقدار درست آن. "
           "شیب فقط برای تغییر کوچک $f$ درست است.")
    return Exercise(2, text, ans)


def k_slope(f, qa, qx):
    return f / (f + qa) - f / (f + qx)


def ex_lu():
    t_k = inp6.reg("hrr.inlet_temperature") + 273.15
    pos = inp6.position("flux trap")
    r = lc6.rates("Lu-176", pos, t_k)
    text = (r"از @tbl-ch31-conv خطای سه قرارداد را برای لوتسیم ۱۷۶ در تله شار بخوانید. بیشتر خطای "
            r"هوگدال با کدام ضریب از بین می‌رود، و چرا؟ (درس @sec-ch31-c-westcott)")
    ans = ("هوگدال " + mq((r["hog"] / r["direct"] - 1) * 100, "+.1f") + "، هوگدال گسترش‌یافته "
           + mq((r["hog_g"] / r["direct"] - 1) * 100, "+.1f") + " و وستکات "
           + mq((r["west"] / r["direct"] - 1) * 100, "+.1f") + " درصد؛ پایه: انتگرال مستقیم. "
           "بیشتر خطا با ضریب وستکات $g(T)=" + num(r["g"], ".3f") + "$ از بین می‌رود. تشدید $0.141$ الکترون‌ولت "
           "سطح مقطع را در ناحیه حرارتی از خط $1/v$ بالاتر نگه می‌دارد، و هوگدال ساده آن خط را فرض می‌کند.")
    return Exercise(2, text, ans)


def ex_lag():
    s = d.silicon()
    lam = s["lam31"]
    ti = 5 * 3600.0
    fr = m.si31_fraction_at_eob(lam, ti)
    w = m.wait_for_residual(lam, ti, 1e-3) / 3600
    text = (r"شمشی $5$ ساعت در شار ثابت است. نیمه‌عمر سیلیکون ۳۱ برابر $2.621$ ساعت است. چه سهمی از فسفر نهایی در پایان تابش هنوز "
            r"سیلیکون ۳۱ است؟ چند ساعت باید صبر کرد تا این سهم به یک‌هزارم برسد؟ (درس @sec-ch31-d-lag)")
    ans = (r"$x=\lambda t_i=" + num(lam * ti, ".4f") + r"$ و سهم $(1-e^{-x})/x=" + num(fr, ".4f")
           + r"$ است؛ پایه: فسفر نهایی. انتظار از @eq-ch31-wait: $t_w=" + num(w, ".2f") + r"\ \mathrm{h}$.")
    return Exercise(2, text, ans)


def ex_bi():
    bi = data.nuclear()["beam_materials"]["Bi"]
    rho = bi["density_g_cm3"]["value"]
    mu2 = bi["mu_rho_cm2_g"]["values"][2] * rho
    mu1 = bi["mu_rho_cm2_g"]["values"][0] * rho
    text = (r"صافی بیسموت $8$ سانتی‌متری چه کسری از فوتون‌های $2$ مگاالکترون‌ولت را عبور می‌دهد؟ چه "
            r"ضخامتی فوتون‌های $1$ مگاالکترون‌ولت را به یک‌صدم می‌رساند؟ ضریب‌های تضعیف در @tbl-ch31-bi "
            r"هستند (درس @sec-ch31-f-quality).")
    ans = (r"با $\mu=" + num(mu2, ".4f") + r"\ \mathrm{cm^{-1}}$: $e^{-\mu t}=" + num(math.exp(-mu2 * 8), ".4f")
           + r"$. ضخامت دوم $\ln100/" + num(mu1, ".4f") + "=" + num(math.log(1e2) / mu1, ".2f")
           + r"$ سانتی‌متر است. هر دو عدد برای باریکه باریک حساب شده‌اند. فوتون پراکنده عبور واقعی را بیشتر می‌کند.")
    return Exercise(2, text, ans)


def ex_axial():
    h_e = data.reg("hrr.active_height") / 10 + 2 * data.reg("hrr.axial_reflector_savings_cm")
    l1 = 2 * h_e / math.pi * math.acos(0.92)
    text = (r"نیمرخ محوری را کسینوسی با ارتفاع $76$ سانتی‌متر بگیرید. بلندترین شمشی که شار دو انتهایش "
            r"دست‌کم $92$ درصد شار وسط آن باشد، چه طولی دارد؟ آیا وارونه کردن شمش این نسبت را "
            r"بهتر می‌کند؟ (درس‌های @sec-ch31-d-uniform و @sec-ch31-d-rotate)")
    ans = (r"$\ell=\dfrac{2H_e}{\pi}\arccos0.92=" + num(l1, ".2f") + r"\ \mathrm{cm}$. شمش در وسط جایگاه است، پس "
           r"وارونه کردن چیزی را عوض نمی‌کند. وارونه کردن فقط اثر جابه‌جا بودن شمش را از بین می‌برد؛ @eq-ch31-flip "
           r"نشان می‌دهد شکل کسینوسی می‌ماند.")
    return Exercise(3, text, ans)


def _alloc(dem=None):
    a = dict(c.reg("allocation"))
    if dem:
        a["ntd_demand_t_per_year"] = dem
    s = d.silicon()
    return a, g.build(a, s, c.position("graphite_row"))


def ex_positions():
    a, (y, val, cap, p_av, dn, da) = _alloc(100.0)
    text = (r"تقاضای سیلیکون $100$ تن در سال است و رآکتور $7.749$ چرخه در سال دارد. یک جایگاه در هر چرخه "
            r"$" + num(y["kg"], ".1f") + r"$ کیلوگرم سیلیکون می‌دهد. چند جایگاه لازم است؟ جواب شما چه چیزی را فرض می‌کند؟ (درس @sec-ch31-g-model)")
    ans = ("تقاضا در هر چرخه " + mq(dn, ".0f") + " کیلوگرم است. پس $" + num(dn, ".0f") + "/" + num(y["kg"], ".1f") + "="
           + num(cap["NTD"], ".3f") + "$ جایگاه لازم است. فرض شده است که تقاضا میان همه چرخه‌ها به طور برابر تقسیم شود، "
           "و جایگاه جز ساعت تخلیه و بارگذاری هیچ‌گاه خالی نماند.")
    return Exercise(3, text, ans)


def ex_feasible():
    a, (y, val, cap, p_av, dn, da) = _alloc(100.0)
    left = p_av - 2 - cap["NTD"] - cap["NAA"]
    text = (r"تقاضای سیلیکون $" + num(cap["NTD"], ".3f") + r"$ جایگاه و تقاضای تحلیل $0.375$ جایگاه است، و دو لوله باریکه ساخته شده است. از هفت "
            r"جایگاه آزاد چند تا می‌ماند؟ قیمت سایه‌ای یک جایگاه اضافه چقدر است؟ (درس @sec-ch31-g-price)")
    res = g.solve_lp(val, cap, p_av, fixed_beam=2)
    price = abs(res.ineqlin.marginals[0])
    ans = ("نیاز " + mq(cap["NTD"] + cap["NAA"] + 2, ".3f") + " جایگاه است و " + mq(left, ".3f")
           + " جایگاه خالی می‌ماند. قیمت سایه‌ای " + ("صفر است" if price < 1e-9 else mq(price, ".1f"))
           + "، چون جایگاه اضافه هم خالی می‌ماند و ارزشی نمی‌سازد.")
    return Exercise(3, text, ans)


def ex_vertex():
    text = (r"در مسئله کوچک درس @sec-ch31-g-dual، ارزش هر شمش سیلیکون از $5$ به $9$ واحد می‌رسد و همه چیز "
            r"دیگر همان می‌ماند. ارزش را در چهار رأس حساب کنید. رأس بهینه و دو قیمت سایه‌ای را بیابید.")
    vals = {k: 9 * k[0] + 4 * k[1] for k in ((0, 0), (12, 0), (8, 8), (0, 12))}
    best = max(vals, key=vals.get)
    assert best == (12, 0)
    # at (12, 0) the place row alone is active: 4 u = 9, v = 0
    u = 9 / 4
    assert 2 * u >= 4 and 48 * u == vals[best]
    ans = ("ارزش در رأس‌های $(0,0)$، $(12,0)$، $(8,8)$ و $(0,12)$ برابر "
           + "، ".join(mq(vals[k], ".0f") for k in vals) + " است. رأس بهینه $(12,0)$ است. "
           "$12$ شمش همه $48$ ساعت جایگاه را مصرف می‌کند، ولی فقط $12$ ساعت از $24$ ساعت کار را. منبعی که تمام نشده قیمتش صفر است: "
           "$w=0$. شمش پذیرفته شده است، پس ارزش آن برابر ارزش منابعش است: $4u+w=9$ و $u=9/4=" + num(u, ".2f") + "$. "
           "تحلیل پذیرفته نشده است و نابرابری آن هم برقرار است: $2u+2w=4.5\\ge4$؛ منابع یک سری بیشتر از خود آن ارزش دارند. "
           "وارسی: $48\\times2.25=108$، همان ارزش بهینه.")
    return Exercise(4, text, ans)


def ex_design_naa():
    hl = {p: data.half_life(p, "s") for p in ("Mn-56", "Mo-99", "Zn-65", "Co-60")}
    text = (r"می‌خواهیم منگنز، کبالت، فلز روی و مولیبدن را در نمونه خاک تعیین کنیم. نیمه‌عمر محصول‌ها: منگنز ۵۶ برابر $"
            + num(hl["Mn-56"] / 3600, ".2f") + r"$ ساعت، مولیبدن ۹۹ برابر $" + num(hl["Mo-99"] / 3600, ".1f")
            + r"$ ساعت، روی ۶۵ برابر $" + num(hl["Zn-65"] / 86400, ".1f") + r"$ روز و کبالت ۶۰ برابر $"
            + num(hl["Co-60"] / 86400 / 365.25, ".2f") + r"$ سال. برای هر عنصر بگویید: "
            r"کدام جایگاه، انتظار کوتاه یا بلند، برهنه یا زیر پوشش کادمیم، و روش نسبی یا روش $k_0$. هر انتخاب را با "
            r"نیمه‌عمر، سهم اپی‌ترمال و شیب نسبت به $f$ توجیه کنید.")
    ans = ("پاسخ کامل این‌ها را دارد: (۱) سهم حرارتی هر عنصر در جایگاه انتخابی، از @tbl-ch31-share؛ (۲) این استدلال که "
           "پوشش کادمیم سهم مولیبدن را در برابر منگنز بالا می‌برد، با عدد بهره گزینشی از @tbl-ch31-epigain؛ (۳) ترتیب شمارش: "
           "اول منگنز، که نیمه‌عمرش چند ساعت است؛ چند روز بعد، پس از واپاشی منگنز، مولیبدن؛ و آخر از همه فلز روی و کبالت، که ماه‌ها و سال‌ها می‌مانند؛ (۴) بودجه عدم قطعیت با بزرگ‌ترین مؤلفه مشخص؛ "
           "(۵) یک تداخل واکنش آستانه‌ای و راه سنجیدن آن؛ (۶) فهرست آنچه باید اندازه گرفته شود، نه فرض.")
    return Exercise(4, text, ans, design=True)


def ex_design_alloc():
    text = (r"برای هفت جایگاه آزاد، ارزش‌های دیگری به سیلیکون، تحلیل و لوله باریکه بدهید. برنامه خطی را "
            r"بنویسید، رأس بهینه و قیمت سایه‌ای را بیابید، و نشان دهید ارزش لوله از چه مقداری به بعد دو لوله را بهینه "
            r"می‌کند. چه کسی باید این ارزش‌ها را تعیین کند؟")
    a, (y, val, cap, p_av, dn, da) = _alloc()
    vx = [-g.solve_lp(val, cap, p_av, fixed_beam=nb).fun - nb * val["beam"] for nb in (0, 1, 2)]
    ans = ("پاسخ کامل این‌ها را دارد: (۱) متغیرها بر حسب جایگاه-چرخه؛ (۲) همه قیدها، با یکا؛ (۳) رأس بهینه و قیمت سایه‌ای، "
           "با وارسی یک جایگاه اضافه؛ (۴) ارزش لوله‌ای که دو رأس را برابر می‌کند، و مقایسه آن با $" + num(vx[0] - vx[1], ".1f") + "$ و $" + num(vx[1] - vx[2], ".1f") + "$ در "
           "درس @sec-ch31-g-price؛ (۵) تحلیل حساسیت به تقاضا، مانند @tbl-ch31-alloc-sens؛ (۶) این جمله که ارزش‌ها تصمیم "
           "صاحبان پردیس‌اند و فیزیک آن‌ها را نمی‌دهد.")
    return Exercise(5, text, ans, design=True)


def ex_optimal_ld():
    gap, blur = 4.0, 0.02
    ld = gap / blur
    pos = c.position("graphite_row")
    text = (r"نشان دهید که $L/D$ خیلی بزرگ‌تر از $l/b$ سودی ندارد؛ $l$ فاصله جسم تا آشکارساز و $b$ تاری آشکارساز است. "
            r"تاری کل را برای $l=4$ سانتی‌متر و $b=0.2$ میلی‌متر، در $L/D$ برابر $200$ و $400$ حساب کنید. "
            r"زمان تابش چند برابر می‌شود؟ (درس @sec-ch31-e-flux)")
    u1, u2 = gap / ld * 10, gap / (2 * ld) * 10
    b = blur * 10
    t1, t2 = math.hypot(u1, b), math.hypot(u2, b)
    ans = (r"در $L/D=l/b=" + num(ld, ".0f") + r"$، $U_\mathrm g=b$ و تاری کل $" + num(t1, ".3f") + r"$ میلی‌متر است. در $400$، "
           r"$U_\mathrm g=" + num(u2, ".2f") + r"$ و تاری کل $" + num(t2, ".3f") + r"$ میلی‌متر است: " + mq((1 - t2 / t1) * 100, ".0f")
           + r" درصد کمتر، پایه مقدار اول. زمان تابش چهار برابر می‌شود. تاری کل هیچ‌گاه کمتر از $b$ نمی‌شود، "
           r"ولی زمان با مربع $L/D$ بالا می‌رود.")
    return Exercise(5, text, ans)


def build():
    return [ex_sdc(), ex_k0(), ex_ntd_fluence(), ex_radio(), ex_slope(), ex_lu(),
            ex_lag(), ex_bi(), ex_axial(), ex_positions(), ex_feasible(), ex_vertex(),
            ex_design_naa(), ex_design_alloc(), ex_optimal_ld()]


if __name__ == "__main__":
    ex = build()
    write(31, "کاربردهای چندمنظوره رآکتور",
          "پانزده تمرین در پنج سطح. دو تمرین «طراحی باز» یک جواب ندارند؛ آنچه پاسخ کامل باید داشته باشد در پیوست "
          "@sec-app-g آمده است. همه جواب‌های عددی نتیجه آموزشی‌اند، نه مقدار طراحی.", ex, [])
