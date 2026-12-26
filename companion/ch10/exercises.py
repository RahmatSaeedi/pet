"""Chapter 10 exercises and answers (D-006). Every number below is computed.

Inputs are register values (benchmark data, tag b) or the chapter's
teaching assumptions (tag c). The answers of the lessons' self-tests live in
the chapter summary, so no self-check block is written here.

v5 (readability rewrite): same fifteen problems, same order and same numbers
as the first draft; new wording. All strings with LaTeX are raw strings.

    python companion/ch10/exercises.py
"""
from __future__ import annotations

import math

import numpy as np

from common import (bz2, data, fuel, height_ext, hrr_solve, model,
                    trap_radius_one_position, water)
from slabcase import mats, thickness
from homayoun.exercises import Exercise, write
import common
import deliverables
import we3_trap
import we12_positions


def m(x, spec):
    """A number as inline mathematics."""
    s = format(x, spec)
    if "e" in s:
        a, b = s.split("e")
        s = a + r"\times10^{" + str(int(b)) + "}"
    return f"${s}$"


def thin_kappas(refl_mat, t):
    """kappa_g / tanh(kappa_g T) of a reflector of thickness t, and s_r."""
    k1, k2, sr = model.reflector_params(refl_mat)
    return k1 / math.tanh(k1 * t), k2 / math.tanh(k2 * t), sr


def reduced_det(f, refl_mat, a, t):
    """Determinant of the reduced 2 x 2 system (eq-ch10-reduced) at k = 1."""
    k1, k2, sr = thin_kappas(refl_mat, t)
    mu2, nu2 = model.bucklings(f, 1.0)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    sm, sn = model.coupling(f, mu2), model.coupling(f, -nu2)
    c, s, th = math.cos(mu * a), math.sin(mu * a), math.tanh(nu * a)
    d1r, d2r = refl_mat.D1, refl_mat.D2
    m11 = f.D1 * mu * s - d1r * k1 * c
    m12 = -(f.D1 * nu * th + d1r * k1)
    m21 = f.D2 * sm * mu * s - d2r * sr * k1 * c + d2r * k2 * (sr - sm) * c
    m22 = -(f.D2 * sn * nu * th + d2r * sr * k1 - d2r * k2 * (sr - sn))
    return m11 * m22 - m12 * m21


def level1():
    ex = []
    f0, f29 = fuel("bu0"), fuel("bu29")
    ex.append(Exercise(
        1, r"دو سوخت را مقایسه کنید: سوخت تازه و سوخت با سوختگی $29.29$ درصد. از ثابت‌های @tbl-ch10-constants، "
           r"$k_\infty$ و نسبت $\phi_2/\phi_1$ محیط بی‌نهایت را برای هر دو حساب کنید. چرا در سوخت سوخته این نسبت "
           r"بیشتر است ولی $k_\infty$ کمتر؟",
        r"سوخت سوخته: $k_\infty$ برابر " + m(model.kinf(f29), ".4f")
        + r" و نسبت دو شار " + m(model.spectral_ratio_inf(f29), ".4f")
        + r"؛ سوخت تازه: " + m(model.kinf(f0), ".4f") + " و "
        + m(model.spectral_ratio_inf(f0), ".4f")
        + r" (@eq-ch10-spectral-inf و @eq-ch08-k2g). با مصرف اورانیم ۲۳۵، $\Sigma_{a2}$ کم می‌شود و $\Sigma_{12}$ "
          r"تقریباً ثابت می‌ماند؛ پس نسبت دو شار بیشتر می‌شود. $k_\infty$ کمتر است، چون $\nu\Sigma_{f2}$ بیشتر از "
          r"$\Sigma_{a2}$ کم شده است: "
        + m(100 * (1 - f29.nSf2 / f0.nSf2), ".0f") + " درصد در برابر "
        + m(100 * (1 - f29.Sa2 / f0.Sa2), ".0f") + " درصد."))
    w = water()
    l1, l2, m2 = model.lengths(w)
    ex.append(Exercise(
        1, r"از ثابت‌های دوگروهی آب، $L_1$، $L_2$ و $M$ را حساب کنید. از این سه طول دو نتیجه بگیرید: بازتابنده آب "
           r"تقریباً از چه ضخامتی به بعد بهتر نمی‌شود؟ چرا در تله شاری با شعاع یک سانتی‌متر، شار حرارتی زیاد نیست؟",
        r"$L_1$، $L_2$ و $M$ به ترتیب " + m(math.sqrt(l1), ".2f") + "، "
        + m(math.sqrt(l2), ".2f") + " و " + m(math.sqrt(m2), ".2f")
        + r" سانتی‌مترند (@eq-ch10-lengths). نوترونی که تا حدود دو برابر $M$ از قلب دور شده باشد، به‌ندرت برمی‌گردد؛ "
          r"پس ضخامت بیشتر از حدود ده سانتی‌متر اثر کمی دارد. در @fig-ch10-materials-gain هم آب در $8.5$ سانتی‌متر به ۹۵ درصد "
          r"بیشترین اثر خود می‌رسد. شعاع یک سانتی‌متر بسیار کمتر از $L_1$ است: بیشتر نوترون‌های سریع بدون کندشدن از "
          r"چنین تله شاری عبور می‌کنند و چشمه نوترون حرارتی آن کوچک است."))
    wl = math.sqrt(w.D2 / w.Sa2)
    b = trap_radius_one_position()
    ratio = 1 - 1 / math.cosh(b / wl)
    ex.append(Exercise(
        1, r"لایه‌ای از آب به نیم‌ضخامت $4.456$ سانتی‌متر را با نظریه تک‌گروهی و ثابت‌های گروه حرارتی بررسی می‌کنیم. شار "
           r"در دو لبه آن صفر است. در همه حجم آن، چشمه‌ای یکنواخت در هر ثانیه $S$ نوترون حرارتی در سانتی‌متر مکعب تولید "
           r"می‌کند. (الف) چرا استدلال @sec-ch10-b-why، که می‌گفت شار بیشینه درونی ندارد، این‌جا درست نیست؟ (ب) شار مرکز "
           r"را بر حسب $S/\Sigma_a$ حساب کنید. (ج) در نظریه دوگروهی کدام جمله کار این چشمه را می‌کند؟",
        r"(الف) آن استدلال برای ماده بدون چشمه بود. این‌جا $D\phi''=\Sigma_a\phi-S$ است و هر جا $S>\Sigma_a\phi$ باشد، "
        r"مشتق دوم منفی است. (ب) جواب $\phi=(S/\Sigma_a)\left[1-\cosh(x/L)/\cosh(b/L)\right]$ است و با $L$ برابر "
        + m(wl, ".3f") + r" سانتی‌متر، شار مرکز " + m(ratio, ".2f")
        + r" برابر $S/\Sigma_a$ می‌شود. (ج) $\Sigma_{12}\phi_1$ در @eq-ch10-twogroup، یعنی آهنگ کندشدن نوترون‌های سریعی "
          r"که از سوخت می‌آیند."))
    return ex


def level2():
    ex = []
    f0 = fuel("bu0")
    b2 = model.cylinder_buckling(30.0, height_ext())
    b2h = model.cylinder_buckling(22.72, height_ext())
    k2, km = model.k_bare(f0, b2), model.k_modified_one_group(f0, b2)
    eh = model.k_modified_one_group(f0, b2h) / model.k_bare(f0, b2h) - 1
    l1, l2, m2 = model.lengths(f0)
    cross = l1 * l2 * b2 * b2 / (1 + m2 * b2)
    ex.append(Exercise(
        2, r"استوانه‌ای برهنه از سوخت تازه با شعاع ۳۰ سانتی‌متر و ارتفاع برون‌یابی‌شده ۷۶ سانتی‌متر داریم. $k$ را با نظریه "
           r"دوگروهی و با نظریه تک‌گروهی اصلاح‌شده حساب کنید. خطای نسبی نظریه دوم را با "
           r"$L_1^2L_2^2B^4/(1+M^2B^2)$ مقایسه کنید. خطا در قلبی با شعاع $22.72$ سانتی‌متر " + m(100 * eh, ".1f")
           + r" درصد بود؛ چرا این‌جا کمتر است؟",
        r"$B^2$ برابر " + m(b2, ".5f") + r" بر سانتی‌متر مربع است. $k$ دوگروهی " + m(k2, ".4f")
        + r" و $k$ تک‌گروهی اصلاح‌شده " + m(km, ".4f") + r" است؛ خطای نسبی "
        + m(100 * (km - k2) / k2, ".2f") + r" درصد. جمله متقاطع " + m(100 * cross, ".2f")
        + r" درصد می‌دهد و از خطای واقعی بیشتر است، چون نوترونی که در گروه سریع شکافت ایجاد می‌کند دیگر در گروه حرارتی "
          r"نشت نمی‌کند و این اثر بخشی از خطا را جبران می‌کند (@sec-ch10-c-onevstwo). در قلب بزرگ‌تر $B^2$ از " + m(b2h, ".4f") + " به " + m(b2, ".4f")
        + r" رسیده است؛ جمله متقاطع با $B^4$ متناسب است و از مخرجش تندتر کوچک می‌شود."))
    fs, refl = mats()
    _, k2w, _ = model.reflector_params(refl["water"])
    kinf_t, m2_t = model.kinf(fs), model.lengths(fs)[2]
    bm = math.sqrt((kinf_t - 1) / m2_t)
    d_ex = model.one_group_savings(fs.D2, refl["water"].D2, 1 / k2w, bm, 10.0)
    d_sm = model.one_group_savings_small(fs.D2, refl["water"].D2, 1 / k2w, 10.0)
    ex.append(Exercise(
        2, r"صرفه‌جویی بازتابنده‌ای از ده سانتی‌متر آب را در تیغه @sec-ch10-e-onegroup با نظریه تک‌گروهی حساب کنید: یک بار با "
           r"@eq-ch10-delta1 و یک بار با تقریب کمانش کوچک، @eq-ch10-delta1-small. برای $D$ هر دو ماده $D_2$ را بگذارید و "
           r"برای $L_r$ آب، با نشت عرضی، " + m(1 / k2w, ".3f")
           + r" سانتی‌متر. کمانش سوخت را از $k_\infty$ و $M^2$ با نشت عرضی، یعنی " + m(kinf_t, ".4f") + " و "
           + m(m2_t, ".2f") + r" سانتی‌متر مربع، حساب کنید. تقریب بیشتر از رابطه کامل می‌دهد یا کمتر؟",
        r"$B=\sqrt{(k_\infty-1)/M^2}$ برابر " + m(bm, ".4f") + r" بر سانتی‌متر است. رابطه کامل " + m(d_ex, ".2f")
        + r" سانتی‌متر و تقریب " + m(d_sm, ".2f")
        + r" سانتی‌متر می‌دهد. تقریب بیشتر است، چون $\arctan u$ برای $u$ مثبت همیشه از $u$ کمتر است."))
    f48 = fuel("bu48")
    mu2, nu2 = model.bucklings(f48, 1.0)
    mu0, nu0 = model.bucklings(f0, 1.0)
    ex.append(Exercise(
        2, r"سوختی با سوختگی $48.36$ درصد داریم و نشت عرضی را کنار می‌گذاریم. با $k=1$ دو ریشه $\mu^2$ و $\nu^2$، طول "
           r"واهلش مُد گذرا $1/\nu$ و ضخامت کل تیغه برهنه بحرانی را حساب کنید. هر عدد نسبت به سوخت تازه چه تغییری می‌کند "
           r"و چرا؟",
        r"$\mu^2$ برابر " + m(mu2, ".5f") + r" و $\nu^2$ برابر " + m(nu2, ".3f")
        + r" بر سانتی‌متر مربع است (@eq-ch10-roots). طول واهلش مُد گذرا " + m(1 / math.sqrt(nu2), ".2f")
        + r" سانتی‌متر است، در برابر " + m(1 / math.sqrt(nu0), ".2f") + r" در سوخت تازه؛ چون جذب حرارتی کمتر و $L_2$ بزرگ‌تر "
          r"است. ضخامت بحرانی تیغه برهنه، $\pi/\mu$، " + m(math.pi / math.sqrt(mu2), ".1f") + r" سانتی‌متر است، در برابر "
        + m(math.pi / math.sqrt(mu0), ".1f") + r" در سوخت تازه؛ چون $k_\infty$ کمتر است و نشت کمتری مجاز است."))
    a10 = model.slab_critical_halfwidth(fs, refl["water"], 10.0)
    bmu = math.sqrt(model.critical_buckling(fs))
    kt1, kt2, _ = thin_kappas(refl["water"], 10.0)
    dets = [reduced_det(fs, refl["water"], a, 10.0) for a in (6.4, 6.8)]
    a_sec = 6.4 - dets[0] * (6.8 - 6.4) / (dets[1] - dets[0])
    ex.append(Exercise(
        2, r"تیغه @sec-ch10-d-critical این بار ده سانتی‌متر آب در هر طرف دارد. این بازتابنده ضخیم نیست؛ پس در "
           r"@eq-ch10-reduced به‌جای $\kappa_g$ همه‌جا $\kappa_g/\tanh\kappa_gT$ بگذارید و $s_r$ را عوض نکنید "
           r"(@sec-ch10-k-slab). دترمینان را برای دو نیم‌ضخامت $6.4$ و $6.8$ سانتی‌متر حساب کنید و یک گام وتری بردارید. بعد "
           r"صرفه‌جویی دوگروهی را حساب کنید و با نتیجه @exr-ch10-5 مقایسه کنید.",
        r"$\kappa_1/\tanh\kappa_1T$ برابر " + m(kt1, ".4f") + r" و $\kappa_2/\tanh\kappa_2T$ برابر " + m(kt2, ".4f")
        + r" بر سانتی‌متر است. دترمینان در دو نیم‌ضخامت " + m(dets[0], ".5f") + " و " + m(dets[1], ".5f")
        + r" است و گام وتری " + m(a_sec, ".2f") + r" سانتی‌متر می‌دهد. نیم‌ضخامت بحرانی از برنامه هم " + m(a10, ".2f") + r" سانتی‌متر است. نیم‌ضخامت تیغه برهنه "
        + m(math.pi / (2 * bmu), ".2f") + r" است، پس صرفه‌جویی " + m(math.pi / (2 * bmu) - a10, ".2f")
        + r" سانتی‌متر می‌شود؛ همان مقدار جدول @exm-ch10-we2. نظریه تک‌گروهی با ثابت‌های حرارتی فقط "
        + m(d_ex, ".2f") + r" سانتی‌متر می‌داد، چون بازگشت نوترون‌های سریع را حساب نمی‌کند."))
    return ex


def level3():
    ex = []
    rt0 = trap_radius_one_position()
    _, m29 = hrr_solve(rt0, fuel_mat=fuel("bu29"))
    _, m0 = hrr_solve(rt0)
    ex.append(Exercise(
        3, r"@exm-ch10-we3 را با سوختی حل کنید که سوختگی همه آن $29.29$ درصد است. $k$ چقدر است؟ نسبت شار حرارتی مرکز تله "
           r"شار به میانگین سوخت چقدر است و چرا از مقدار سوخت تازه کمتر است؟",
        r"$k$ برابر " + m(m29["k"], ".4f") + r" و نسبت شار " + m(m29["phi2_centre"] / m29["phi2_fuel"], ".2f")
        + r" است، در برابر " + m(m0["phi2_centre"] / m0["phi2_fuel"], ".2f")
        + r" با سوخت تازه. سوخت سوخته نوترون حرارتی را کمتر جذب می‌کند؛ پس شار حرارتی میانگین خود سوخت، که در مخرج نسبت "
          r"است، بیشتر می‌شود."))
    beta = data.reg("hrr.beta_eff")
    trap = model.with_extra_absorption(water(), 0.03)
    _, mt = hrr_solve(rt0, trap=trap)
    se = deliverables.sigma_eff()
    ex.append(Exercise(
        3, r"هدف‌هایی در تله شار محک می‌گذارید که جذب افزوده آن‌ها $\Delta\Sigma_{a2}=0.03\ \mathrm{cm^{-1}}$ است. اول با "
           r"@eq-ch10-depression پیش‌بینی کنید شار میانگین چند برابر می‌شود. بعد مسئله را با برنامه حل کنید و پیش‌بینی را "
           r"وارسی کنید. واکنش‌پذیری قلب چند دلار کم می‌شود؟",
        r"پیش‌بینی با $\Sigma_\mathrm{eff}$ برابر " + m(se, ".4f") + r" بر سانتی‌متر: شار "
        + m(1 / (1 + 0.03 / se), ".3f") + r" برابر می‌شود. حل عددی " + m(mt["phi2_trap"] / m0["phi2_trap"], ".3f")
        + r" می‌دهد. واکنش‌پذیری " + m(-model.reactivity(mt["k"], m0["k"]) / beta, ".2f")
        + r" دلار کم می‌شود، با $\beta_\mathrm{eff}=0.007275$ (@exm-ch10-load)."))
    sol_c, _ = we3_trap.graphite_faces_solve(rt0)
    saved = common.graphite
    common.graphite = lambda corrected=True: saved(False)
    we3_trap.graphite = common.graphite
    sol_p, _ = we3_trap.graphite_faces_solve(rt0)
    common.graphite = saved
    we3_trap.graphite = saved
    ex.append(Exercise(
        3, r"در @exm-ch10-we3 مدلی هم بود که دور سوخت یک ردیف گرافیت و پشت آن آب داشت. آن را دو بار حل کنید: یک بار با "
           r"$\Sigma_{12}$ چاپ‌شده گرافیت و یک بار با یک‌دهم آن، که این فصل به کار می‌برد. اختلاف واکنش‌پذیری چند "
           r"[pcm]{.ltr} است؟ آن را با اختلاف مدل این فصل با محاسبه [ANL]{.ltr} در @tbl-ch10-k-labs مقایسه کنید.",
        r"$k$ با مقدار چاپ‌شده " + m(sol_p.k, ".4f") + r" و با مقدار این فصل " + m(sol_c.k, ".4f")
        + r" است؛ اختلاف " + m(1e5 * model.reactivity(sol_p.k, sol_c.k), ".0f")
        + r" [pcm]{.ltr}. این تقریباً دو برابر اختلاف $888$ [pcm]{.ltr} مدل ما با [ANL]{.ltr} است. پس مقدار نادرست یک "
          r"ثابت می‌تواند $k$ را بیشتر از اختلاف مدل با یک محاسبه منتشرشده تغییر دهد (@exm-ch10-constants)."))
    return ex


def level4():
    ex = []
    fs, refl = mats()
    g = refl["graphite"]
    k_ex = model.slab_k(fs, g, 15.0, thickness())
    ks = [model.fd_solve([(fs, 15.0), (g, thickness())], "slab", hh, 0.0,
                         "zero", 1e-11).k for hh in (0.5, 0.25, 0.125)]
    order = model.richardson_order(*ks)
    ex.append(Exercise(
        4, r"برنامه حجم محدود را برای تیغه‌ای با نیم‌ضخامت ۱۵ سانتی‌متر و $24.3$ سانتی‌متر گرافیت اجرا کنید، با گام‌های "
           r"$0.5$، $0.25$ و $0.125$ سانتی‌متر. $k$ را با جواب دترمینان مقایسه کنید و مرتبه همگرایی را حساب کنید. چرا "
           r"این آزمون راستی‌آزمایی است و نه صحه‌گذاری؟",
        r"جواب دترمینان " + m(k_ex, ".6f") + r" است. خطاها "
        + m(abs(ks[0] - k_ex), ".1e") + "، " + m(abs(ks[1] - k_ex), ".1e") + " و "
        + m(abs(ks[2] - k_ex), ".1e") + r" است و مرتبه همگرایی " + m(order, ".2f")
        + r". هر دو روش **همان** معادله‌های دوگروهی را با همان ثابت‌ها حل می‌کنند. توافق آن‌ها نشان می‌دهد معادله‌ها درست حل "
          r"شده‌اند، نه این‌که قلب واقعی را درست توصیف می‌کنند (@sec-ch10-v)."))
    _, m55 = hrr_solve(5.5)
    _, mref = hrr_solve(trap_radius_one_position())
    ex.append(Exercise(
        4, r"مدیر می‌پرسد: «اگر روزی هم $^{177}\mathrm{Lu}$ با فعالیت ویژه زیاد بخواهیم و هم $^{131}\mathrm{I}$ از "
           r"هدف‌های بزرگ، چند تله شار لازم است و هر کدام چه اندازه‌ای باید باشد؟» با مدل این فصل دست‌کم سه گزینه بسازید و "
           r"مقایسه کنید.",
        r"یک پاسخ کامل این پنج بخش را دارد. (۱) معیار هر محصول را جدا می‌کند: برای $^{177}\mathrm{Lu}$ شار حرارتی مرکز، و "
        r"برای $^{131}\mathrm{I}$ ظرفیت تابش، یعنی حاصل‌ضرب حجم در شار حرارتی میانگین. (۲) نشان می‌دهد که تله شار محک یا کمی بزرگ‌تر بیشترین شار مرکز را "
        r"دارد. برای نمونه، با شعاع $5.5$ سانتی‌متر، $k$ برابر " + m(m55["k"], ".4f") + r" است و شار مرکز "
        + m(m55["phi2_centre"] / mref["phi2_fuel"], ".2f") + r" برابر میانگین سوخت در قلب رآکتور همایون، در برابر "
        + m(mref["phi2_centre"] / mref["phi2_fuel"], ".2f")
        + r" در خود آن قلب. (۳) هدف‌های بزرگ را به بازتابنده یا جایگاه دوم می‌برد و افت شار هر دو جا را با "
          r"@eq-ch10-depression حساب می‌کند. (۴) کاهش واکنش‌پذیری و قله توان هر گزینه را می‌نویسد و می‌گوید انتخاب میان آن‌ها "
          r"تصمیم مدیر است، نه نتیجه محاسبه. (۵) می‌نویسد که مقدار مطلق شار را این مدل نمی‌دهد و محاسبه سه‌بعدی چندگروهی لازم "
          r"است (@sec-ch10-u).",
        design=True))
    pos = we12_positions.solve()
    ex.append(Exercise(
        4, r"برای تابش نمونه‌های بزرگ، جایگاهی در بازتابنده لازم است. دو پیشنهاد هست: در آب، درست کنار سوخت؛ یا پشت ردیف "
           r"گرافیت. با @exm-ch10-positions شار و طیف دو جا را مقایسه کنید. بعد دست‌کم چهار معیار بنویسید که این مدل درباره‌شان "
           r"چیزی نمی‌گوید.",
        r"بیشینه شار حرارتی در آب کنار سوخت " + m(pos[0][5][2], ".2f") + r" برابر میانگین سوخت و پشت گرافیت "
        + m(pos[1][5][2], ".2f")
        + r" برابر است. نسبت شار سریع به حرارتی در هر دو جا حدود $0.6$ است. پس آب کنار سوخت شار بیشتری می‌دهد و طیف دو جا "
          r"تقریباً یکی است. معیارهای دیگر: اثر نمونه بر واکنش‌پذیری و بر توان سوخت کناری، گرمای گاما (فصل @sec-ch23)، "
          r"دسترسی و جابه‌جایی نمونه (فصل @sec-ch31)، و فضای استخر. نتیجه یک مقایسه آموزشی است، نه طرح جایگاه.",
        design=True))
    return ex


def level5():
    ex = []
    fs, refl = mats()
    be = refl["Be"]
    d_be2 = model.slab_savings_two_group(fs, be, 10.0)
    _, kb2, _ = model.reflector_params(be)
    bm = math.sqrt((model.kinf(fs) - 1) / model.lengths(fs)[2])
    d_be1 = model.one_group_savings(fs.D2, be.D2, 1 / kb2, bm, 10.0)
    ex.append(Exercise(
        5, r"صرفه‌جویی بازتابنده‌ای از ده سانتی‌متر بریلیم را در تیغه این فصل دو بار حساب کنید: با نظریه دوگروهی و با نظریه تک‌گروهی "
           r"با ثابت‌های حرارتی. جذب گروه سریع بریلیم در جدول منفی است. این عدد در کدام محاسبه وارد می‌شود و چه اثری دارد؟",
        r"نظریه دوگروهی " + m(d_be2, ".2f") + r" و نظریه تک‌گروهی " + m(d_be1, ".2f")
        + r" سانتی‌متر می‌دهد. جذب منفی، که تولید نوترون با واکنش $(n,2n)$ است، فقط در محاسبه دوگروهی وارد می‌شود: "
          r"$\Sigma_{R1}$ و $\kappa_1$ را کم می‌کند و صرفه‌جویی را زیاد. در نظریه تک‌گروهی با ثابت‌های حرارتی هیچ عددی از گروه "
          r"سریع نیست."))
    rt0 = trap_radius_one_position()
    sol, _ = hrr_solve(rt0)
    w = model.with_transverse(water(), bz2())
    fl = model.with_transverse(fuel("bu0"), bz2())
    i = int(np.max(np.where(sol.region == 0)[0]))
    p1e = model.edge_value(sol, sol.phi1, i, w.D1, fl.D1)
    p2e = model.edge_value(sol, sol.phi2, i, w.D2, fl.D2)
    c_full = model.trap_interior(w, rt0, p1e, p2e)[1]
    c_half = model.trap_interior(w, rt0, p1e, 0.5 * p2e)[1]
    c_fast = model.trap_interior(w, rt0, 0.5 * p1e, p2e)[1]
    ex.append(Exercise(
        5, r"در مرز تله شار محک $\phi_1$ برابر " + m(p1e, ".3f") + r" و $\phi_2$ برابر " + m(p2e, ".3f")
           + r" است (@sec-ch10-h-principle). با @eq-ch10-trap-centre شار حرارتی مرکز را در سه حالت حساب کنید: با همین "
             r"مقدارها؛ با نصف شدن شار حرارتی مرز؛ با نصف شدن شار سریع مرز. کدام تغییر شار مرکز را بیشتر کم می‌کند و این "
             r"درباره منبع نوترون حرارتی مرکز چه نشان می‌دهد؟",
        r"شار مرکز در سه حالت " + m(c_full, ".3f") + "، " + m(c_half, ".3f") + " و " + m(c_fast, ".3f")
        + r" است. نصف شدن شار حرارتی مرز، شار مرکز را " + m(100 * (1 - c_half / c_full), ".0f")
        + r" درصد کم می‌کند و نصف شدن شار سریع مرز، " + m(100 * (1 - c_fast / c_full), ".0f")
        + r" درصد. پس بیشتر نوترون‌های حرارتی مرکز از نوترون‌های سریعی می‌آیند که در خود آب کند شده‌اند، نه از نوترون‌های "
          r"حرارتی سوخت."))
    return ex


def build():
    return level1() + level2() + level3() + level4() + level5()


def main():
    write(10, "نظریه دوگروهی، بازتابنده و تله شار",
          "پانزده تمرین، از مقایسه دو سوخت تا منبع نوترون‌های مرکز تله شار. تمرین‌های سطح ۱ و ۲ با کاغذ، ماشین‌حساب و "
          "@tbl-ch10-constants حل می‌شوند. برای سطح ۳ به بعد برنامه‌های فصل لازم‌اند. دو تمرین «طراحی باز» یک پاسخ درست "
          "ندارند؛ معیار پاسخ خوب در پیوست @sec-app-g آمده است، کنار پاسخ بقیه.",
          build(), [])


if __name__ == "__main__":
    main()
