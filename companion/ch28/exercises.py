"""Chapter 28 exercises and answers (computed by code), decision D-006."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import common  # noqa: E402,F401
from common import data, model as m  # noqa: E402
import p_yield as y  # noqa: E402
from homayoun.exercises import Exercise, write  # noqa: E402

B0 = data.reg("cyclotron28.b0_centre_T")


def _foil(um: float):
    """Energy after a copper-stand-in foil, foil power, EOB activity of one
    water target after 1 h at 50 uA (all from the model, no literals)."""
    sc = m.s_of("copper", "pstar")
    e = m.energy_after(18.0, um * 1e-4 * common.RHO_CU, sc)
    yy = y.y_per_proton("O18", e, 3.0)
    th = data.half_life("F-18", "s")
    a = m.eob_activity(yy, 50e-6, 3600.0, th) / 1e9
    return e, m.beam_power(50e-6, 18.0 - e), a


def _pure_o18() -> float:
    """Atoms per 18 MeV proton in a target of pure oxygen-18 (oxygen PSTAR)."""
    sp = data.nuclear()["stopping_power28"]
    eo, so = [float(x) for x in sp["E_MeV"]], [float(x) for x in sp["O"]["S_total"]]
    return m.thick_yield(y.table("O18"), 18.0, 3.0, lambda t: m.interp(t, eo, so), 1.0,
                         data.nuclear()["atomic_weight"]["O"]["value"])


def build() -> list:
    ex = []
    # 1 frequency of a proton at B
    f1 = m.f_cyclotron(1.5) / 1e6
    ex.append(Exercise(1, r"بسامد چرخش یک پروتون کند در میدان $1.5\ \mathrm{T}$ چقدر است؟ شعاع مدار "
                       r"آن در $5\ \mathrm{MeV}$ چقدر است (بدون تصحیح نسبیتی و با آن)؟",
                       rf"$f=15.245\times1.5={f1:.2f}\ \mathrm{{MHz}}$. شعاع غیرنسبیتی "
                       rf"$\sqrt{{2m_pT}}/(eB)$: ${math.sqrt(2*m.MP*5)/(m.C*1.5)*1e6:.4f}\ \mathrm{{m}}$؛ "
                       rf"با تصحیح: ${m.radius(5.0, 1.5):.4f}\ \mathrm{{m}}$ "
                       rf"({(m.radius(5.0,1.5)/(math.sqrt(2*m.MP*5)/(m.C*1.5)*1e6)-1)*100:.2f} درصد بیشتر، بر پایه مقدار غیرنسبیتی)."))
    # 2 gamma and frequency drop (H-minus: everything before the stripper)
    g12 = m.gamma(12.0, m.MHM)
    ex.append(Exercise(1, r"برای یون $\mathrm{H}^-$ با $12\ \mathrm{MeV}$، $\gamma$، کاهش نسبی بسامد در میدان یکنواخت (بر پایه بسامد $T\to0$) و لغزش فاز "
                       r"در هر دور را برای مرتبه هماهنگ ۴ بیابید.",
                       rf"$\gamma={g12:.5f}$ (جرم $\mathrm{{H}}^-$ برابر ${m.MHM:.3f}\ \mathrm{{MeV}}$)؛ بسامد ${(1-1/g12)*100:.3f}$ درصد کمتر؛ "
                       rf"لغزش فاز با رابطه دقیق $2\pi h(\gamma-1)$ (@eq-ch28-slip): ${math.degrees(m.phase_slip(12.0)):.2f}°$ در هر دور. "
                       rf"(در $18\ \mathrm{{MeV}}$ همین رابطه ${math.degrees(m.phase_slip(18.0)):.2f}°$ می‌دهد؛ تقریب $2\pi h(1-1/\gamma)$ فقط برای انرژی کم است و "
                       rf"${math.degrees(2*math.pi*4*(1-1/m.gamma(18.0,m.MHM))):.2f}°$ می‌دهد.)"))
    # 3 turns, and the same with every crossing 30 degrees off the crest
    n40, c30 = m.turns(18.0, 0.040), math.cos(math.radians(30.0))
    ex.append(Exercise(1, r"با ولتاژ $40\ \mathrm{kV}$ در هر عبور از شکاف و دو عبور در هر دور، چند دور تا $18\ \mathrm{MeV}$؟ "
                       r"اگر ولتاژ دو برابر شود؟ اگر ولتاژ همان $40\ \mathrm{kV}$ بماند ولی ذره هر بار در فاز $30$ درجه به شکاف برسد، "
                       r"شمار دورها و رواداری بسامد $1/(4hN)$ (با $h=4$) چه می‌شوند؟",
                       rf"${n40:.0f}$ دور؛ با $80\ \mathrm{{kV}}$، ${m.turns(18.0,0.080):.1f}$ دور. در فاز $30$ درجه، انرژی هر عبور "
                       rf"$40\cos30^\circ={40*c30:.1f}$ کیلوالکترون‌ولت است: ${n40/c30:.0f}$ دور به جای ${n40:.0f}$. رواداری از "
                       rf"${1e4/(16*n40):.1f}\times10^{{-4}}$ به ${1e4*c30/(16*n40):.1f}\times10^{{-4}}$ می‌رسد، به همان نسبت $\cos30^\circ$ کوچک‌تر."))
    # 4 R0 and radius
    ex.append(Exercise(2, r"برای $\mathrm{H}^-$ در $B_0=1.2\ \mathrm{T}$، $R_0$ و شعاع هم‌زمان‌گرد برای $T=10$ و $16\ \mathrm{MeV}$ را بیابید. "
                       r"ورقه لایه‌کن باید از $r(18)=0.5039\ \mathrm{m}$ چند میلی‌متر به سوی مرکز برود تا انرژی باریکه $16\ \mathrm{MeV}$ شود؟",
                       rf"$R_0={m.R0(B0,m.MHM):.4f}\ \mathrm{{m}}$؛ $r(10)={m.radius_at_t(10.0,B0,m.MHM):.4f}$؛ "
                       rf"$r(16)={m.radius_at_t(16.0,B0,m.MHM):.4f}\ \mathrm{{m}}$. جابه‌جایی ورقه "
                       rf"${(m.radius_at_t(18.0,B0,m.MHM)-m.radius_at_t(16.0,B0,m.MHM))*1e3:.1f}\ \mathrm{{mm}}$ است؛ شیب لبه، "
                       r"$73.5$ کیلوالکترون‌ولت بر میلی‌متر، $27.2$ میلی‌متر می‌داد، چون شیب به سوی مرکز کمتر می‌شود."))
    # 5 vertical focusing
    g = m.gamma(18.0, m.MHM)
    ex.append(Exercise(2, r"برای $18\ \mathrm{MeV}$ و تپه و دره پله‌ای با دامنه $a=0.25$ و لبه راست، "
                       r"$\nu_z^2$ و کمترین دامنه برای تمرکز عمودی را بیابید.",
                       rf"$\nu_z^2=-(\gamma^2-1)+a^2={m.nu_z2(g,0.25):+.4f}$ (مثبت: باریکه در جهت عمودی پایدار است)؛ کمترین دامنه "
                       rf"$a=\sqrt{{\gamma^2-1}}={math.sqrt(g*g-1):.4f}$."))
    # 6 power
    ex.append(Exercise(2, r"توان باریکه $35\ \mathrm{\mu A}$ با $16.5\ \mathrm{MeV}$ و شار توان باریکه یکنواخت روی لکه‌ای به قطر $8\ \mathrm{mm}$ چقدر است؟",
                       rf"$P={m.beam_power(35e-6,16.5):.1f}\ \mathrm{{W}}$؛ "
                       rf"شار ${m.beam_power(35e-6,16.5)/(math.pi*0.4**2):.0f}\ \mathrm{{W/cm^2}}$."))
    # 7 range
    ew, sw, rw = m.pstar("water")
    ex.append(Exercise(2, r"با جدول [PSTAR]{.ltr}، چه ضخامت آب پروتون $14\ \mathrm{MeV}$ را به $6\ \mathrm{MeV}$ می‌رساند؟",
                       rf"${rw[ew.index(14.0)]-rw[ew.index(6.0)]:.4f}\ \mathrm{{g/cm^2}}$ = "
                       rf"${(rw[ew.index(14.0)]-rw[ew.index(6.0)])*10:.2f}\ \mathrm{{mm}}$."))
    # 8 Bethe
    ex.append(Exercise(3, r"توان توقف آب برای $10\ \mathrm{MeV}$ را با فرمول بته حساب کنید و با جدول بسنجید. "
                       r"درصد اختلاف را با پایه بگویید.",
                       rf"بته ${m.bethe(10.0,'water'):.2f}$، جدول ${sw[ew.index(10.0)]:.2f}\ \mathrm{{MeV\,cm^2/g}}$؛ "
                       rf"${(m.bethe(10.0,'water')/sw[ew.index(10.0)]-1)*100:+.2f}$ درصد، بر پایه جدول."))
    # 9 yield window
    yv = y.y_per_proton("O18", 18.0, 3.0)
    y16 = y.y_per_proton("O18", 16.0, 3.0)
    ex.append(Exercise(3, r"اگر انرژی ورودی به آب غنی‌شده از $18$ به $16\ \mathrm{MeV}$ برسد، بازده به ازای هر پروتون چند درصد کم می‌شود "
                       r"(پایه: بازده $18\to3$)؟",
                       rf"$Y(18)={yv*1e3:.4f}\times10^{{-3}}$ و $Y(16)={y16*1e3:.4f}\times10^{{-3}}$؛ ${(1-y16/yv)*100:.1f}$ درصد کمتر."))
    # 11 EOB
    th = data.half_life("F-18", "s")
    ex.append(Exercise(3, r"فعالیت پایان بمباران $^{18}\mathrm{F}$ با $40\ \mathrm{\mu A}$ و $45$ دقیقه تابش ($18\to3\ \mathrm{MeV}$، بدون ورقه پنجره) چقدر است؟",
                       rf"${m.eob_activity(yv,40e-6,45*60.0,th)/1e9:.1f}\ \mathrm{{GBq}}$ "
                       rf"(فعالیت اشباع ${m.sat_activity(yv,40e-6)/1e9:.1f}$)."))
    # 12 conceptual
    ex.append(Exercise(1, r"چرا نیروی مغناطیسی کار نمی‌کند ولی ماشین می‌تواند انرژی بدهد؟ و چرا بسامد گردش یک ذره غیرنسبیتی "
                       r"به سرعتش بستگی ندارد؟ در چند جمله توضیح دهید.",
                       "نیرو بر سرعت عمود است پس $\\vec F\\cdot\\vec v=0$؛ انرژی را میدان الکتریکی شکاف می‌دهد. "
                       "از $qvB=mv^2/r$ داریم $\\omega=qB/m$ و $v$ حذف می‌شود؛ ذره سریع‌تر دایره بزرگ‌تری می‌پیماید و زمان دور همان است."))
    # 13 compare three foils (no choice of a foil: Chapter 29)
    f15, f25, f50 = _foil(15.0), _foil(25.0), _foil(50.0)
    spot = math.pi * 0.5 ** 2  # cm2, spot diameter 10 mm
    ex.append(Exercise(4, r"سه ورقه پنجره $15$، $25$ و $50$ میکرومتری (مس، به‌جای فلز واقعی ورقه) را برای هدف آب $^{18}\mathrm{O}$ با $50\ \mathrm{\mu A}$ مقایسه کنید. "
                       r"انرژی پروتون پس از ورقه، توان جذب‌شده در ورقه، شار توان جذب‌شده روی لکه $10\ \mathrm{mm}$ و فعالیت پایان بمباران یک ساعت را در یک جدول بیاورید. "
                       r"کدام کمیت با ضخامت بسیار عوض می‌شود و کدام تقریباً نه؟ چه پرسش‌هایی درباره ضخامت با فیزیک این فصل پاسخ ندارند؟",
                       rf"از $15$ تا $50$ میکرومتر: انرژی پس از ورقه ${f15[0]:.2f}$، ${f25[0]:.2f}$ و ${f50[0]:.2f}\ \mathrm{{MeV}}$؛ توان در ورقه ${f15[1]:.1f}$، ${f25[1]:.1f}$ و ${f50[1]:.1f}\ \mathrm{{W}}$؛ "
                       rf"شار ${f15[1]/spot:.0f}$، ${f25[1]/spot:.0f}$ و ${f50[1]/spot:.0f}\ \mathrm{{W/cm^2}}$؛ فعالیت ${f15[2]:.1f}$، ${f25[2]:.1f}$ و ${f50[2]:.1f}\ \mathrm{{GBq}}$. "
                       rf"توان ورقه ${f50[1]/f15[1]:.1f}$ برابر می‌شود و فعالیت فقط ${(1-f50[2]/f15[2])*100:.1f}$ درصد کم می‌شود، بر پایه ورقه $15$ میکرومتری. "
                       "استحکام و خنک‌سازی ورقه پرسش این فصل نیست؛ فصل ۲۹ به آن‌ها می‌پردازد.", design=True))
    # 14 four runs compared: beam minutes and the split of the current (computed here, water after the foil)
    e_f, _, _ = _foil(25.0)
    sat_o = m.sat_activity(y.y_per_proton("O18", e_f, 3.0), 50e-6) / 1e9

    def t_min(a_gbq: float, sat: float, nuc: str) -> float:
        return -data.half_life(nuc, "s") * math.log2(1 - a_gbq / sat) / 60

    t9, t72 = t_min(9.0, sat_o, "F-18"), t_min(7.2, sat_o, "F-18")
    sat_cu = m.sat_activity(y.y_per_proton("Ni64", 12.0, 9.0), 20e-6) / 1e9
    sat_ga = m.sat_activity(y.y_per_proton("Zn68", 14.0, 9.0), 20e-6) / 1e9
    a_cu, a_ga = data.reg("cyclotron28.cu64_run_eob_GBq"), data.reg("cyclotron28.ga68_run_eob_GBq")
    t_cu, t_ga = t_min(a_cu, sat_cu, "Cu-64"), t_min(a_ga, sat_ga, "Ga-68")
    p_s = 0.99
    w2 = 0.5 * p_s
    w1 = 2.5 * w2 / (1 + 2.5 * w2)
    f1s = w1 / (1 - (1 - w1) * (1 - w2))
    ex.append(Exercise(5, r"زمان باریکه چهار سری ساخت را حساب و مقایسه کنید: دو سری فلوئور ۱۸ ($9.0$ و $7.2\ \mathrm{GBq}$، $50\ \mu\mathrm{A}$، پس از ورقه پنجره)، "
                       rf"مس ۶۴ (${a_cu:.1f}\ \mathrm{{GBq}}$ از نیکل ۶۴) و گالیم ۶۸ (${a_ga:.1f}\ \mathrm{{GBq}}$ از فلز روی ۶۸)، هر دو با $20\ \mu\mathrm{{A}}$؛ "
                       r"همه فعالیت‌ها در پایان بمباران‌اند (@tbl-ch28-assumptions). چرا زمان مس ۶۴ بسیار بلندتر از گالیم ۶۸ است؟ "
                       r"با مدل @eq-ch28-share و پوشش زاویه‌ای $0.50$ برای ورقه دوم، ورقه اول چه پوششی باید داشته باشد تا جریان به نسبت $50$ به $20$ تقسیم شود؟ فرض‌های خود را بنویسید.",
                       rf"زمان‌ها ${t9:.1f}$ و ${t72:.1f}$ دقیقه برای فلوئور ۱۸، ${t_cu:.0f}$ دقیقه برای مس ۶۴ و ${t_ga:.1f}$ دقیقه برای گالیم ۶۸. "
                       rf"مس ۶۴ دو دلیل دارد: فعالیت اشباعش کمتر است (${sat_cu:.0f}$ در برابر ${sat_ga:.0f}\ \mathrm{{GBq}}$) و نیمه‌عمرش $12.70$ ساعت است در برابر $67.7$ دقیقه، "
                       rf"پس آهسته‌تر به اشباع نزدیک می‌شود. پوشش ورقه اول $a_1={w1/p_s:.3f}$ است، $F_1={f1s:.4f}$ و جریان شتاب‌گرفته $50/F_1={50/f1s:.1f}\ \mu\mathrm{{A}}$، برابر جمع دو جریان. "
                       "فرض‌ها: پنجره‌های انرژی پرتو و غناهای جدول فرض‌ها، ورقه پنجره فقط برای آب، و پوشش ثابت در هر عبور.", design=True))
    # 15 sensitivity to the cross section
    _, _, a25 = _foil(25.0)
    two = 2.0 * a25
    pure = 2.0 * m.eob_activity(_pure_o18(), 50e-6, 3600.0, th) / 1e9
    ex.append(Exercise(5, r"عدم قطعیت سطح مقطع توصیه‌شده $^{18}\mathrm{O}(p,n)$ را شش تا هشت درصد بگیرید. فعالیت دو هدف پس از یک ساعت با $50\ \mu\mathrm{A}$، پس از ورقه، "
                       r"در چه بازه‌ای است؟ آیا عدد راهنمای آژانس برای دو هدف، $2\times166.5=333\ \mathrm{GBq}$، درون این بازه است؟ پایه هر درصد را بگویید. "
                       r"هدفی از اکسیژن ۱۸ خالص، بدون هیدروژن، چه تفاوتی می‌کند؟",
                       rf"فعالیت محاسبه‌شده ${two:.1f}\ \mathrm{{GBq}}$ است و با $\pm8$ درصد، ${two*0.92:.0f}$ تا ${two*1.08:.0f}\ \mathrm{{GBq}}$. "
                       rf"$333$ بیرون این بازه است: حتی بالای بازه ${(1-two*1.08/333)*100:.0f}$ درصد کمتر از آن است، بر پایه $333$. "
                       rf"هدف آبی با $18\ \mathrm{{MeV}}$ به عدد راهنما نمی‌رسد. اکسیژن ۱۸ خالص با همین حساب، بدون ورقه، ${pure:.0f}\ \mathrm{{GBq}}$ برای دو هدف می‌دهد: "
                       "پس عدد راهنما از فیزیک این واکنش بیرون نیست. راهنما نمی‌گوید برای چه هدف و چه غنایی است."))
    # 16 bunches
    i_b, h4 = 50e-6, 4
    f_rf = h4 * m.f_cyclotron(B0, 0.0, m.MHM)
    q_b = i_b / f_rf
    t_acc = m.turns(18.0, 0.040) / (f_rf / h4)
    ex.append(Exercise(2, r"باریکه سیکلوترون پیوسته نیست: یون‌ها فقط نزدیک قله ولتاژ شتاب می‌گیرند، پس در هر چرخه ولتاژ یک **بسته** ([bunch]{.ltr}) یون از شکاف می‌گذرد. "
                       r"جریان میانگین $50\ \mu\mathrm{A}$ و بسامد ولتاژ $73.1\ \mathrm{MHz}$ است. هر بسته چند کولن بار و چند یون دارد؟ "
                       r"اگر هر یون $12.3$ میکروثانیه در ماشین باشد، چند یون هم‌زمان در ماشین‌اند؟",
                       rf"بار هر بسته $I/f_\mathrm{{rf}}=50\times10^{{-6}}/(73.1\times10^{{6}})={q_b*1e13:.2f}\times10^{{-13}}\ \mathrm{{C}}$ است، یعنی ${q_b/m.E_CHARGE*1e-6:.2f}$ میلیون یون. "
                       rf"در ماشین $I\,t/e=50\times10^{{-6}}\times12.3\times10^{{-6}}/1.602\times10^{{-19}}={i_b*t_acc/m.E_CHARGE*1e-9:.1f}\times10^{{9}}$ یون است. "
                       r"راه دیگر: $225$ دور، هر دور $4$ بسته، پس $900$ بسته: $900\times4.27\times10^{6}=3.8\times10^{9}$."))
    return ex


if __name__ == "__main__":
    write(28, "فیزیک سیکلوترون",
          "پانزده تمرین از ساده به دشوار؛ پاسخ‌ها در پیوست @sec-app-g با همان برنامه ساخته شده‌اند. مقدارهای آموزشی در متن "
          "فصل آمده‌اند.", build(), [])
