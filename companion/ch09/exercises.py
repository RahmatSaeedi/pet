"""Chapter 9 exercises and answers (D-006). Every number below is computed.

Inputs are register values (benchmark data, tag b) read through common.reg,
the chapter's model functions, or illustrative values stated in the exercise
text. The answers to the lessons' self-tests live in the chapter summary.

Text lives in RAW strings; T() puts the computed numbers in at [[name]] or
[[name:format]], so no LaTeX command ever passes through an escape.

    python companion/ch09/exercises.py
"""
from __future__ import annotations

import math
import re

from scipy.optimize import brentq

import lessons
import resint
import thermal_spectrum
import we4_moderation
import we9_loading
from common import (FUELS, anl_kinf, bell_fit, cell_widths, four_factor,
                    h_ratio, leakage, meat_anl, meat_from_register, model,
                    nu235, nu238_fast, reg, sigma_b_equivalence,
                    sigma_p_regions, sigma_pot_u, spec, tau_moderator,
                    thermal_cp, thermal_regions, u238_table, v_meat, xs, xs3g)
from homayoun.exercises import Exercise, write


def num(x, f=".4f"):
    """A number for math mode: Latin digits, 1.2e-04 -> 1.2 times 10^{-4}."""
    s = format(x, f)
    if "e" in s:
        a, b = s.split("e")
        return a + r"\times10^{" + str(int(b)) + "}"
    return s


def T(text, **v):
    """Fill [[name]] and [[name:format]] with computed numbers."""
    def sub(m):
        name, _, f = m.group(1).partition(":")
        x = v[name]
        return x if isinstance(x, str) else num(x, f or ".4f")
    out = re.sub(r"\[\[([A-Za-z0-9_:.+]+)\]\]", sub, text)
    assert "[[" not in out, out
    return " ".join(out.split())


def mk(k1, k0):
    """Reactivity change rho(k1) - rho(k0) in mk."""
    return (model.rho_from_k(k1) - model.rho_from_k(k0)) * 1e3


def i_eff_hom(sigma_b):
    """U-238 effective resonance integral for a background sigma_b (NR,
    resonances below 1 keV plus the 1/v tail above 0.625 eV)."""
    g = reg("ch09.res_grid")
    tab = u238_table(reg("ch09.fuel_temp_K"))
    return (model.i_res_homogeneous(tab, sigma_b, sigma_pot_u(), int(g[0]),
                                    g[1])
            + model.i_one_over_v(xs("U-238", "sigma_g"), 0.625))


def i_eff_table(sigma_b):
    """I_eff read from the NR table (resint.txt): ln I linear in ln sigma_b
    between the two bracketing rows."""
    rows = resint.solve()[5]                    # (sigma_b, I NR, I WR)
    for (s0, i0, _), (s1, i1, _) in zip(rows, rows[1:]):
        if s0 <= sigma_b <= s1:
            t = math.log(sigma_b / s0) / math.log(s1 / s0)
            return i0 * (i1 / i0) ** t
    raise ValueError(sigma_b)


# ======================================================================
# level 1
# ======================================================================
def ex_generations():
    lam = reg("hrr.generation_time") * 1e-6          # s
    t, k_up, k_sub = 0.1, 1.0002, 0.98             # illustrative (text)
    gens = t / lam
    n99 = math.ceil(math.log(0.01) / math.log(k_sub))
    text = T(r"""زمان نسل نوترون در قلب محک $43.74$ میکروثانیه است. فرض کنید
    نوترون تأخیری نداریم. (الف) در یک دهم ثانیه چند نسل می‌گذرد؟ (ب) با
    $k=1.0002$ جمعیت نوترون در این زمان چند برابر می‌شود؟ (پ) در مجموعه‌ای
    زیربحرانی با $k=0.98$ یک چشمه نوترون ثابت روشن می‌کنیم. جمعیت نهایی چند
    برابر تولید چشمه در یک نسل است، و پس از چند نسل به ۹۹ درصد آن می‌رسیم؟""")
    ans = T(r"""(الف) $0.1/(43.74\times10^{-6})=[[g:.0f]]$ نسل. (ب)
    $1.0002^{[[g:.0f]]}=[[r:.2f]]$ (@eq-ch09-generations-power). دو ده‌هزارم
    اضافه در هر نسل، جمعیت را در یک دهم ثانیه ۶۰ درصد بزرگ‌تر می‌کند.
    نوترون‌های تأخیری این رشد را بسیار کندتر می‌کنند (فصل @sec-ch12). (پ)
    $1/(1-0.98)=[[m:.0f]]$ برابر (@eq-ch09-source-mult). پس از $n$ نسل به کسر
    $1-k^n$ از این مقدار رسیده‌ایم. شرط $0.98^n=0.01$ عدد [[n]] نسل را
    می‌دهد، نزدیک [[ms:.0f]] میلی‌ثانیه.""",
            g=gens, r=math.exp(gens * math.log(k_up)), m=1 / (1 - k_sub),
            n="$" + str(n99) + "$", ms="$" + num(n99 * lam * 1e3, ".0f") + "$")
    assert 55 < 100 * (math.exp(gens * math.log(k_up)) - 1) < 62
    return Exercise(1, text, ans)


def ex_balance():
    f5, f8, a_nf, leak = 470, 4, 256, 270            # illustrative (text)
    n0 = f5 + f8 + a_nf + leak
    assert n0 == 1000
    nu5, nu8 = nu235(), nu238_fast()
    k = (nu5 * f5 + nu8 * f8) / n0
    k2 = (nu5 * (f5 - 10) + nu8 * f8) / n0
    text = T(r"""از هزار نوترون یک نسل، ۴۷۰ تا در اورانیم ۲۳۵ و ۴ تا در
    اورانیم ۲۳۸ شکافت ایجاد کرده‌اند. ۲۵۶ نوترون بدون ایجاد شکافت جذب شده‌اند
    و ۲۷۰ نوترون نشت کرده‌اند. هر شکافت این دو هسته به ترتیب $[[n5]]$ و
    $[[n8:.3f]]$ نوترون می‌دهد. (الف) $k$ چقدر است؟ (ب) نسبت نوترون‌های تازه
    به نوترون‌های **جذب‌شده** چقدر است و چرا از $k$ بزرگ‌تر است؟ (پ) هدفی در
    قلب می‌گذاریم که ده نوترون جذب می‌کند و همه این ده نوترون از شکافت
    اورانیم ۲۳۵ کم می‌شوند. $k$ و واکنش‌پذیری چقدر تغییر می‌کنند؟""",
             n5=nu5, n8=nu8)
    ans = T(r"""(الف) $(470\times[[n5]]+4\times[[n8:.3f]])/1000=[[k]]$. (ب)
    $[[r]]$. مخرج فقط ۷۳۰ نوترون جذب‌شده را دارد و نشت را ندارد. پس این نسبت
    برآوردی از $k_\infty$ همین مواد است و $k$ برابر حاصل‌ضرب آن در احتمال عدم
    نشت، $0.730$، است. (پ) $k=[[k2]]$ و $\Delta\rho=[[d:.1f]]$ میلی‌کا. جذب
    هر نوترون در هدف، $[[n5:.2f]]$ نوترون از نسل بعد کم می‌کند.""",
            n5=nu5, n8=nu8, k=k, r=k * n0 / (n0 - leak), k2=k2, d=mk(k2, k))
    return Exercise(1, text, ans)


def ex_atoms():
    e, m5, w_u = spec("meu")
    mu = m5 / e
    n = meat_from_register("meu")
    anl = meat_anl("meu")
    dif = max(abs(n[k] / anl[k] - 1) for k in ("N5", "N8", "NAl"))
    assert dif < 1e-4
    text = T(r"""سوخت ۴۵ درصدی محک در هر مجموعه [[m5]] گرم اورانیم ۲۳۵ دارد.
    ۴۰ درصد جرم مغز آن اورانیم و بقیه آلومینیم است. حجم مغز یک مجموعه
    $[[v:.1f]]\ \mathrm{cm^3}$ است. (الف) جرم کل اورانیم، اورانیم ۲۳۸ و
    آلومینیم مغز را حساب کنید (@eq-ch09-masses). (ب) سه چگالی عددی را در یکای
    $10^{24}\ \mathrm{cm^{-3}}$ به دست آورید (@eq-ch09-atom-density). (پ) از
    هر صد اتم مغز چند تا آلومینیم است؟""", m5="۳۲۰", v=v_meat())
    assert m5 == 320 and abs(w_u - 0.40) < 1e-9
    tot = n["N5"] + n["N8"] + n["NAl"]
    ans = T(r"""(الف) $320/0.45=[[mu:.0f]]$ گرم اورانیم، $[[m8:.0f]]$ گرم
    اورانیم ۲۳۸ و $[[mu:.0f]]\times0.60/0.40=[[mal:.0f]]$ گرم آلومینیم. (ب)
    $N_5=[[n5:.3e]]$، $N_8=[[n8:.3e]]$ و $N_\mathrm{Al}=[[nal:.3e]]$. محک
    همین عددها را چاپ کرده است و اختلاف کمتر از یک در ده‌هزار است. (پ) ۹۳
    اتم. اورانیم ۴۰ درصد جرم و ۷ درصد اتم‌های مغز است.""",
            mu=mu, m8=mu - m5, mal=mu * (1 - w_u) / w_u, n5=n["N5"],
            n8=n["N8"], nal=n["NAl"])
    assert round(100 * n["NAl"] / tot) == 93
    return Exercise(1, text, ans)


# ======================================================================
# level 2
# ======================================================================
def ex_eta():
    r = {}
    for fu in FUELS:
        m = meat_anl(fu)
        sa5, sf5, sa8 = xs3g(fu)[2][:3]
        r[fu] = (m["N8"] / m["N5"],
                 model.eta_mix(nu235(), m["N5"], sf5, sa5, m["N8"], sa8),
                 m["N8"] * sa8 / (m["N5"] * sa5 + m["N8"] * sa8),
                 sa5, sf5, sa8)
    text = T(r"""سطح مقطع‌های حرارتی سه سوخت محک به بارن این است:
    سوخت ۹۳ درصد $\sigma_{a5}=[[a1:.1f]]$، $\sigma_{f5}=[[f1:.1f]]$ و
    $\sigma_{a8}=[[b1:.2f]]$؛ سوخت ۴۵ درصد $[[a2:.1f]]$، $[[f2:.1f]]$ و
    $[[b2:.2f]]$؛ سوخت ۲۰ درصد $[[a3:.1f]]$، $[[f3:.1f]]$ و $[[b3:.2f]]$. نسبت
    $N_8/N_5$ به ترتیب $[[r1:.3f]]$، $[[r2:.2f]]$ و $[[r3:.2f]]$ است. (الف)
    ضریب تولید $\eta$ را برای هر سه حساب کنید (@eq-ch09-eta). (ب) $N_8/N_5$
    پنجاه و سه برابر شده است. چرا $\eta$ فقط $1.7$ درصد کم می‌شود؟""",
             a1=r["heu"][3], f1=r["heu"][4], b1=r["heu"][5], r1=r["heu"][0],
             a2=r["meu"][3], f2=r["meu"][4], b2=r["meu"][5], r2=r["meu"][0],
             a3=r["leu"][3], f3=r["leu"][4], b3=r["leu"][5], r3=r["leu"][0])
    assert round(r["leu"][0] / r["heu"][0]) == 53
    assert round(100 * (1 - r["leu"][1] / r["heu"][1]), 1) == 1.7
    ans = T(r"""(الف) $[[e1:.3f]]$، $[[e2:.3f]]$ و $[[e3:.3f]]$. (ب) سطح مقطع
    جذب حرارتی اورانیم ۲۳۵ بیش از دویست برابر سطح مقطع جذب حرارتی اورانیم
    ۲۳۸ است. حتی در سوخت ۲۰ درصد فقط $[[s:.1f]]$ درصد نوترون‌هایی که اورانیم جذب
    می‌کند در اورانیم ۲۳۸ جذب می‌شوند. اثر بزرگ اورانیم ۲۳۸ در جذب تشدیدی
    است و در $p$ شمرده می‌شود، نه در $\eta$.""",
            e1=r["heu"][1], e2=r["meu"][1], e3=r["leu"][1],
            s=100 * r["leu"][2])
    return Exercise(2, text, ans)


def ex_futil():
    rows, tot = lessons.f_shares()
    a = {name: s * t for name, s, t in rows}
    zeta = 1.06                                       # illustrative (text)
    a_u, a_al = a["U in meat"], a["Al in meat"]
    rest = a["clad"] + a["water"] + a["extra"]
    f_flat = a_u / tot
    f_z = a_u / (a_u + a_al + zeta * rest)
    cp = thermal_cp(meat_anl("leu"))
    sets = thermal_spectrum.solve()[2]
    (u0, _, w0, _), f0_2200 = sets["all at 2200 m/s"][:2]
    (u1, _, w1, _), f_mix = sets["MIXED: lattice U, reflector water"][:2]
    text = T(r"""حاصل‌ضرب $\Sigma_aw$ لایه‌های نیم‌سلول کم‌غنا را از
    @tbl-ch09-buckets بردارید. (الف) ضریب بهره‌گیری حرارتی را با شار یکنواخت
    حساب کنید. (ب) فرض کنید شار غلاف، آب و ناحیه اضافی همه $1.06$ برابر شار
    مغز است. $f$ چقدر می‌شود (@eq-ch09-f-zeta)؟ آن را با $[[cp]]$ روش احتمال
    برخورد مقایسه کنید. (پ) همکاری برای همین سلول با شار یکنواخت $f=[[fm:.3f]]$
    به دست آورده است. در جدول او $\sigma_{a5}=[[u1:.1f]]$ بارن از طیف شبکه و
    $\Sigma_a=[[w1]]\ \mathrm{cm^{-1}}$ از آب بازتابنده آمده است. مقدارهای
    $2200\ \mathrm{m/s}$ این دو $[[u0:.1f]]$ بارن و $[[w0]]\ \mathrm{cm^{-1}}$
    هستند. نسبت هر عدد او را به مقدار $2200\ \mathrm{m/s}$ حساب کنید. از این دو
    نسبت چطور می‌فهمید عددها از یک طیف نیستند؟""", cp=cp["f"], fm=f_mix,
             u1=u1, w1=w1, u0=u0, w0=w0)
    ans = T(r"""(الف) جمع همه لایه‌ها $[[tot:.5f]]$ و $f=[[f0]]$. (ب)
    $f=[[fz]]$، با فقط یک ده‌هزارم اختلاف. سه نسبت شار واقعی $1.018$،
    $1.066$ و $1.081$ اند و $1.06$ به میانگینشان نزدیک است. (پ) برای اورانیم
    ۲۳۵ نسبت $[[q5:.2f]]$ و برای آب $[[qw:.2f]]$ است. سطح مقطع جذب هر دو ماده
    در این گروه تقریباً با $1/v$ متناسب است. پس در یک طیف، هر دو نسبت باید
    تقریباً برابر باشند. آب ضخیم بیرون قلب طیف کم‌انرژی‌تری از شبکه دارد و
    سطح مقطع جذبش بزرگ‌تر است. وقتی هر دو ماده از یک طیف‌اند، مثلاً هر دو با
    مقدار $2200\ \mathrm{m/s}$، $f=[[f22:.3f]]$ می‌شود. عدد همکار نزدیک چهار
    درصد کوچک‌تر است و این اختلاف علت فیزیکی ندارد.""",
            tot=tot, f0=f_flat, fz=f_z, q5=u1 / u0, qw=w1 / w0, f22=f0_2200)
    rel = [x / cp["avg"][0] for x in cp["avg"]]
    assert [round(x, 3) for x in rel[1:]] == [1.018, 1.066, 1.081], rel
    assert round(1e4 * abs(cp["f"] - f_z)) == 1, cp["f"] - f_z
    assert 3.5 < 100 * (1 - f_mix / f_flat) < 4.5
    return Exercise(2, text, ans)


def ex_p():
    mats, xsv, _, _, i_res, tail, n8w, _ = lessons.p_parts()
    i0 = i_res + tail
    s_w = sum(x[1] * x[2] * x[3] for x in mats[:2]) / xsv
    text = T(r"""در مخلوط همگن محک $N_8w_F=[[n:.3e]]\ \mathrm{b^{-1}}$، توان
    کندکنندگی کل $[[x:.4f]]$ و انتگرال تشدید مؤثر $[[i:.1f]]$ بارن است. (الف)
    $p$ را حساب کنید (@eq-ch09-p-cell). (ب) سوخت گرم می‌شود و $I_\mathrm{eff}$
    ده درصد بالا می‌رود. $p$ چقدر می‌شود؟ (پ) به جای آن، چگالی آب ده درصد کم
    می‌شود. $[[s:.1f]]$ درصد توان کندکنندگی از آب است. $p$ چقدر می‌شود؟ چرا
    دو پاسخ تقریباً یکی‌اند؟""", n=n8w, x=xsv, i=i0, s=100 * s_w)
    ans = T(r"""(الف) $-\ln p=[[e:.4f]]$ و $p=[[p0]]$. (ب) $-\ln p$ به $1.1$
    برابر می‌رسد و $p=[[p1]]$. (پ) توان کندکنندگی به $[[q:.4f]]$ برابر می‌رسد و
    $p=[[p2]]$. $-\ln p$ نسبت جذب تشدیدی به توان کندکنندگی است. ده درصد
    افزایش صورت و ده درصد کاهش مخرج تقریباً یک اثر دارند. در حالت اول سوخت
    بیشتر جذب می‌کند و در حالت دوم نوترون بیشتر در انرژی تشدیدها می‌ماند.""",
            e=n8w * i0 / xsv, p0=model.resonance_escape(n8w, i0, xsv),
            p1=model.resonance_escape(n8w, 1.1 * i0, xsv), q=1 - 0.1 * s_w,
            p2=model.resonance_escape(n8w, i0, xsv * (1 - 0.1 * s_w)))
    return Exercise(2, text, ans)


# ======================================================================
# level 3
# ======================================================================
def ex_six():
    g = reg("hrr_xs2g.fuel_leu_bu0")
    b2 = reg("hrr.anl_buckling_cm2")
    d = model.k_two_group_bare(g, b2)
    tau, l2, kinf = d["tau"], d["L2"], d["kinf"]
    d1, d2, a1, a2, f1, f2, s12 = g[:7]
    qa, qb, qc = tau * l2, tau + l2, 1.0 - kinf
    bc_six = (-qb + math.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)
    bc = brentq(lambda x: model.k_two_group_bare(g, x)["k"] - 1.0, 1e-5, 0.1)
    h = reg("hrr.active_height") / 10.0
    fast = f1 / (f1 + f2 * s12 / a2)
    text = T(r"""ثابت‌های دوگروهی سلول کم‌غنا در محک این است: $D_1=[[d1:.4g]]$ و
    $D_2=[[d2:.4g]]\ \mathrm{cm}$؛ و در یکای $\mathrm{cm^{-1}}$:
    $\Sigma_{a1}=[[a1:.4g]]$، $\Sigma_{a2}=[[a2:.4g]]$،
    $\nu\Sigma_{f1}=[[f1:.4g]]$، $\nu\Sigma_{f2}=[[f2:.4g]]$ و
    $\Sigma_{1\to2}=[[s:.4g]]$. کمانش قلب
    $B^2=[[b:.4e]]\ \mathrm{cm^{-2}}$ است. (الف) $L_1^2$، $L_2^2$، دو احتمال
    عدم نشت و $k_\infty$ را حساب کنید. $k_\infty P_\mathrm{FNL}P_\mathrm{TNL}$
    چقدر است؟ (ب) $k$ دقیق دوگروهی $[[k]]$ است. چرا حاصل‌ضرب شما کمتر شد؟ (پ)
    این شبکه در چه کمانشی بحرانی است؟ ضلع مکعب برهنه بحرانی چقدر است؟""",
             d1=d1, d2=d2, a1=a1, a2=a2, f1=f1, f2=f2, s=s12, b=b2, k=d["k"])
    ans = T(r"""(الف) $L_1^2=[[l1:.2f]]$ و $L_2^2=[[l2:.3f]]\ \mathrm{cm^2}$،
    $P_\mathrm{FNL}=[[pf]]$، $P_\mathrm{TNL}=[[pt]]$، $k_\infty=[[ki]]$ و
    حاصل‌ضرب $[[pr]]$. (ب) [[fs:.0f]] درصد نوترون‌های تازه از شکافت‌های گروه
    سریع می‌آیند. این شکافت‌ها پیش از نشت حرارتی رخ می‌دهند، ولی حاصل‌ضرب
    ساده $P_\mathrm{TNL}$ را بر آن‌ها هم اعمال می‌کند (@eq-ch09-six-exact).
    (پ) با فرمول ساده، $L_1^2L_2^2B^4+(L_1^2+L_2^2)B^2+1-k_\infty=0$ می‌دهد
    $B^2=[[b1:.3e]]$ و با مدل دقیق $[[b2:.3e]]\ \mathrm{cm^{-2}}$. ضلع مکعب
    $\pi\sqrt{3/B^2}=[[c:.1f]]$ سانتی‌متر است، با شار صفر روی وجه‌ها.""",
            l1=tau, l2=l2, pf=d["P_FNL"], pt=d["P_TNL"], ki=kinf,
            pr=kinf * d["P_FNL"] * d["P_TNL"], b1=bc_six, b2=bc,
            c=math.pi * math.sqrt(3.0 / bc),
            fs="$" + num(100 * fast, ".0f") + "$")
    assert h == 60.0
    return Exercise(3, text, ans)


def ex_escape():
    tr = thermal_regions(meat_anl("leu"))
    t0 = tr["st"][0] * 2 * cell_widths()[0]
    v = {}
    for i, t in enumerate((t0, 2 * t0, 1.0), start=1):
        p = float(model.p_escape_slab(t))
        v[f"t{i}"] = t
        v[f"p{i}"] = p
        v[f"w{i}"] = 1.0 / (1.0 + 2.0 * t)
        v[f"a{i}"] = 2.0 * t * p / (1.0 - p)
    # the answer states this pattern; stop if the numbers change it
    assert v["a1"] < 1 < v["a2"] < v["a3"], v
    text = T(r"""ضخامت نوری مغز کم‌غنا در گروه حرارتی $[[t1]]$ است. (الف)
    احتمال گریز نخستین پرواز را از @eq-ch09-pesc-slab برای این مغز، برای مغزی
    دو برابر ضخیم‌تر و برای صفحه‌ای با $\mathcal T=1$ حساب کنید. (ب) همان سه
    عدد را از تقریب گویای ویگنر، $1/(1+2\mathcal T)$، به دست آورید. (پ) ضریب
    بل $a$ باید در هر حالت چقدر باشد تا $a/(a+2\mathcal T)$ برابر مقدار دقیق
    شود؟ چرا نمی‌شود یک $a$ برای همه صفحه‌ها به کار برد؟""", **v)
    ans = T(r"""(الف) $[[p1]]$، $[[p2]]$ و $[[p3]]$. (ب) $[[w1]]$، $[[w2]]$ و
    $[[w3]]$. (پ) $a=[[a1:.3f]]$، $[[a2:.3f]]$ و $[[a3:.3f]]$. برای مغز
    محک تقریب گویا احتمال گریز را کمی بیشتر از مقدار درست می‌دهد و برای دو
    صفحه ضخیم‌تر کمتر از آن. پس $a$ با ضخامت نوری عوض می‌شود. در این فصل $a=[[af:.3f]]$ را برای همین سلول و برای
    تشدیدهای اورانیم ۲۳۸ برازش کردیم (@sec-ch09-f-dancoff).""",
            af=bell_fit(), **v)
    return Exercise(3, text, ans)


def ex_dancoff():
    meat = meat_anl("leu")
    w0 = cell_widths()[0]
    taum = tau_moderator(meat)
    c = model.dancoff_slab(taum)
    sp_o = sigma_p_regions(meat)["meat_other"]
    xsv = lessons.xi_sigma_v(meat)
    v, gaps = {}, []
    for i, (cc, a) in enumerate([(0.0, 1.0), (c, 1.0), (c, bell_fit())],
                                start=1):
        sb = sigma_b_equivalence(meat, cc, a)
        ie, it = i_eff_hom(sb), i_eff_table(sb)
        gaps.append(abs(it / ie - 1))
        v[f"e{i}"] = model.sigma_escape(4.0 * w0, cc, a)
        v[f"s{i}"], v[f"i{i}"] = sb, ie
        v[f"p{i}"] = model.resonance_escape(meat["N8"] * w0, ie, xsv)
    assert max(gaps) < 0.005, gaps
    text = T(r"""ضخامت نوری پراکندگی میان دو مغز همسایه $[[t]]$ است و
    پراکندگی هسته‌های دیگر درون مغز $[[so:.3f]]\ \mathrm{cm^{-1}}$. (الف)
    ضریب دانکوف را حساب کنید. (ب) سطح مقطع گریز و $\sigma_d$ را برای صفحه
    تنها ($C=0$)، برای شبکه با $a=1$ و برای شبکه با $a=[[a:.3f]]$ به دست آورید
    (@eq-ch09-escape-xs). (پ) $I_\mathrm{eff}$ را از @tbl-ch09-resint با
    درون‌یابی بخوانید و $p$ سلول را بسازید. صفحه‌های همسایه $p$ را بزرگ‌تر
    می‌کنند یا کوچک‌تر؟""", t=taum, so=sp_o, a=bell_fit())
    ans = T(r"""(الف) $C=2E_3([[t]])=[[c]]$. (ب) $\Sigma_e$ برابر $[[e1:.2f]]$،
    $[[e2:.2f]]$ و $[[e3:.2f]]\ \mathrm{cm^{-1}}$ و $\sigma_d$ برابر
    $[[s1:.0f]]$، $[[s2:.0f]]$ و $[[s3:.0f]]$ بارن است. (پ) $I_\mathrm{eff}$
    برابر $[[i1:.1f]]$، $[[i2:.1f]]$ و $[[i3:.1f]]$ بارن و $p$ برابر
    $[[p1:.3f]]$، $[[p2:.3f]]$ و $[[p3:.3f]]$ است. صفحه‌های همسایه $p$ را
    **بزرگ‌تر** می‌کنند: نوترونی که از یک مغز گریخته است ممکن است پیش از
    برخورد با آب به مغز دیگری برسد. پس گریز مؤثر کمتر، خودحفاظی بیشتر و جذب
    تشدیدی کمتر می‌شود.""", t=taum, c=c, **v)
    return Exercise(3, text, ans)


def ex_homog():
    cp = thermal_cp(meat_anl("leu"))
    tr = cp["regions"]
    w, phi = tr["widths"], cp["avg"]
    one = [1.0] * 4
    nusf = [tr["nusf"], 0.0, 0.0, 0.0]
    sa0, sa1 = (model.homogenize(tr["sa"], x, w) for x in (one, phi))
    nf0, nf1 = (model.homogenize(nusf, x, w) for x in (one, phi))
    eta = tr["nusf"] / tr["sa_u"]
    rel = [x / phi[0] for x in phi]
    assert abs(nf1 / sa1 - eta * cp["f"]) < 1e-9
    text = T(r"""شار حرارتی میانگین غلاف، آب و ناحیه اضافی به ترتیب
    $[[r1:.3f]]$، $[[r2:.3f]]$ و $[[r3:.3f]]$ برابر شار مغز است. ثابت‌های
    لایه‌ها در @tbl-ch09-layers است و $\nu\Sigma_f$ مغز
    $[[nf:.3f]]\ \mathrm{cm^{-1}}$. (الف) $\bar\Sigma_a$ و
    $\overline{\nu\Sigma_f}$ سلول را یک بار فقط با وزن حجم و یک بار با وزن
    شار و حجم حساب کنید (@eq-ch09-fvw). (ب) نسبت
    $\overline{\nu\Sigma_f}/\bar\Sigma_a$ را در حالت دوم با $\eta f$ مقایسه
    کنید و بگویید چرا باید برابر باشند. (پ) چرا وزن‌دهی شار و حجم، ضریب پخش
    را به این سادگی نمی‌دهد؟""",
             r1=rel[1], r2=rel[2], r3=rel[3], nf=tr["nusf"])
    ans = T(r"""(الف) با وزن حجم $[[sa0]]$ و $[[nf0]]$، و با وزن شار و حجم
    $[[sa1]]$ و $[[nf1]]\ \mathrm{cm^{-1}}$. شار مغز کمترین است، پس وزن مغز
    کم می‌شود و هر دو عدد پایین می‌آیند. (ب) هر دو $[[q]]$ است. مخرج مشترک
    دو میانگین حذف می‌شود و می‌ماند نوترون تازه تقسیم بر همه جذب حرارتی سلول.
    (پ) نشت آهنگ واکنش نیست و به شیب شار بستگی دارد، نه به خود شار. برای
    لایه‌های بسیار نازک‌تر از پویش آزاد، $\Sigma_{tr}$ را میانگین می‌گیریم و
    $\bar D=1/(3\bar\Sigma_{tr})$ را می‌سازیم (@sec-ch09-h-weighting).""",
            sa0=sa0, sa1=sa1, nf0=nf0, nf1=nf1, q=eta * cp["f"])
    return Exercise(3, text, ans)


# ======================================================================
# level 4
# ======================================================================
def ex_density():
    r = {}
    for fu in FUELS:
        e, m5, _ = spec(fu)
        r[fu] = (e, m5, m5 / e / v_meat())
    q80 = reg("leu_fuels.qualified_1980")
    u92, si = reg("leu_fuels.u3o8_1992"), reg("leu_fuels.u3si2_qualified")
    # pattern stated in the answer
    assert r["heu"][2] < q80[0] < r["meu"][2] < q80[1]
    assert u92 < r["leu"][2] < si
    text = T(r"""سه سوخت محک با یک حجم مغز، $[[v:.1f]]\ \mathrm{cm^3}$، ساخته
    شده‌اند: ۲۸۰ گرم اورانیم ۲۳۵ با غنای ۹۳ درصد، ۳۲۰ گرم با ۴۵ درصد و ۳۹۰
    گرم با ۲۰ درصد. (الف) چگالی اورانیم هر سه مغز را حساب کنید
    (@eq-ch09-u-density). (ب) در سال ۱۹۸۰ بیشترین چگالی تأییدشده
    $[[q1:.1f]]$ برای آلیاژ اورانیم–آلومینیم و $[[q2:.1f]]\ \mathrm{g/cm^3}$
    برای $\mathrm{UAl_x}$ و $\mathrm{U_3O_8}$ بود. در ۱۹۹۲ به $[[u:.1f]]$ برای
    $\mathrm{U_3O_8}$ و $[[s:.1f]]$ برای $\mathrm{U_3Si_2}$ رسید. هر مغز را با
    کدام سوخت می‌شد ساخت؟ (پ) چگالی سوخت ۲۰ درصدی چند برابر سوخت ۹۳ درصدی
    است و این نسبت از کدام دو عامل ساخته می‌شود؟""",
             v=v_meat(), q1=q80[0], q2=q80[1], u=u92, s=si)
    ans = T(r"""(الف) $[[a:.2f]]$، $[[b:.2f]]$ و $[[c:.2f]]\ \mathrm{g/cm^3}$.
    (ب) اولی با هر سوختی، حتی آلیاژ ۱۹۸۰. دومی با $\mathrm{UAl_x}$ و
    $\mathrm{U_3O_8}$ همان سال، ولی نه با آلیاژ. سومی فقط با
    $\mathrm{U_3Si_2}$. پس کاهش غنا تا ۲۰ درصد به ساخت سوخت پرچگالی وابسته
    بود. (پ) $[[r:.2f]]$ برابر: $[[m:.2f]]$ از اورانیم ۲۳۵ بیشتر و $[[e:.2f]]$
    از نسبت غناها.""", a=r["heu"][2], b=r["meu"][2], c=r["leu"][2],
            r=r["leu"][2] / r["heu"][2], m=r["leu"][1] / r["heu"][1],
            e=r["heu"][0] / r["leu"][0])
    return Exercise(4, text, ans)


def ex_channel():
    v = we4_moderation.solve()
    meat = meat_anl("leu")
    d = {}
    for i, ww in enumerate((0.09, cell_widths()[2], 0.14), start=1):
        w = we4_moderation.widths_for(ww)
        x = four_factor("leu", meat, widths=w, bell=v["a"])
        lk = leakage(h_ratio(w))
        d[f"r{i}"] = we4_moderation.ratio(w)
        d[f"k{i}"] = x["k"]
        d[f"c{i}"] = x["k"] * lk["P_FNL"] * lk["P_TNL"]
        # the answer says every option is below the peak of the core
        assert d[f"r{i}"] < v["keff_best_ratio"]
    # ... and that k_inf of the three differs by about one per cent
    assert 0.9 < 100 * (max(d["k1"], d["k2"], d["k3"]) / min(d["k1"], d["k2"], d["k3"]) - 1) < 1.2
    assert d["c1"] < d["c2"] < d["c3"]
    text = T(r"""سه پهنا برای نیم‌کانال آب سلول کم‌غنا پیش روی شماست: $0.09$،
    $0.1115$ (محک) و $0.14$ سانتی‌متر. همه لایه‌های دیگر ثابت‌اند. با برنامه
    `we4_moderation.py` مقدار $k_\infty$ سلول و $k$ قلب برهنه هم‌ارز را برای هر
    سه حساب کنید. یک پهنا پیشنهاد کنید و از آن دفاع کنید. دست کم چهار چیز را
    در نظر بگیرید: $k_\infty$، نشت، علامت اثر چگالی آب و گرفتن گرما از صفحه.""")
    ans = T(r"""عددهای مرجع، به ترتیب سه پهنا: نسبت آب به سوخت $[[r1:.2f]]$،
    $[[r2:.2f]]$ و $[[r3:.2f]]$؛ $k_\infty$ برابر $[[k1:.3f]]$، $[[k2:.3f]]$ و
    $[[k3:.3f]]$؛ $k$ قلب برهنه $[[c1:.3f]]$، $[[c2:.3f]]$ و $[[c3:.3f]]$. پاسخ
    خوب این‌ها را دارد. (۱) $k_\infty$ سه گزینه فقط یک درصد فرق دارد. خطای مدل
    چهارعاملی در $k_\infty$ چهار درصد است، پس این مدل نمی‌گوید $k_\infty$ کدام
    بزرگ‌تر است. $k$ قلب برهنه با کانال پهن‌تر ۹ درصد بالا می‌رود و این تغییر
    از نشت کمتر می‌آید. (۲) نسبت آب به سوخت در هر سه گزینه از
    $[[b:.1f]]$ کمتر است، یعنی از نسبتی که $k$ قلب برهنه را بیشینه می‌کند. پس
    قلب در هر سه کم‌کندشده است و با کم شدن چگالی آب $k$ پایین می‌آید. (۳) کانال باریک‌تر آب کمتری از کنار هر صفحه می‌گذراند و
    دمای صفحه و افت فشار را بالا می‌برد (فصل‌های @sec-ch20 و @sec-ch21). کانال
    پهن‌تر قلب را بزرگ‌تر و شار را در توان ثابت کمتر می‌کند. (۴) پاسخ
    می‌گوید مدل چه چیزهایی را ندارد: بازتابنده، تله شار و محاسبه گرما. هیچ کدام از این
    عددها مقدار طراحی نیست.""", b=v["keff_best_ratio"], **d)
    return Exercise(4, text, ans, design=True)


def ex_validation():
    k = {fu: four_factor(fu, xs_fuel=fu)["k"] for fu in FUELS}
    a = {fu: anl_kinf(fu) for fu in FUELS}
    g = reg("hrr_xs2g.fuel_leu_bu0")
    k_rec = model.k_two_group_bare(g, 0.0)["kinf"]
    text = T(r"""می‌خواهیم یک برنامه محاسبه سلول بخریم و پیش از به کار بردن آن
    را بیازماییم. طرحی برای راستی‌آزمایی و صحه‌گذاری آن بنویسید: کدام کمیت‌ها،
    در برابر کدام مرجع، و چگونه معیار پذیرش تعیین می‌شود؟ با مدل همین فصل شروع
    کنید و $k_\infty$ آن را برای سه سوخت با $[[a1:.4f]]$، $[[a2:.4f]]$ و
    $[[a3:.4f]]$ محک مقایسه کنید.""", a1=a["heu"], a2=a["meu"], a3=a["leu"])
    ans = T(r"""مدل فصل $[[k1]]$، $[[k2]]$ و $[[k3]]$ می‌دهد؛ اختلاف
    $[[d1:+.1f]]$، $[[d2:+.1f]]$ و $[[d3:+.1f]]$ درصد است. هر سه اختلاف یک علامت
    دارند، پس سوگیری‌اند: چهار عامل بخشی از جذب پیش از حرارتی شدن را نمی‌شمارند
    (@sec-ch09-g-uncounted). پاسخ خوب این‌ها را
    دارد. (۱) کمیت‌ها: $k_\infty$ سه سوخت، تازه و با سوختگی؛ ضریب دانکوف؛
    سطح مقطع‌های گروهی؛ و در فصل @sec-ch10، $k$ و شار قلب. (۲) پیش از محک،
    حالت‌هایی که پاسخشان را با دست می‌دانیم: سلول با شار یکنواخت، احتمال گریز
    از صفحه، و حفظ آهنگ جذب در همگن‌سازی. (۳) مونت‌کارلو با همان هندسه، به
    عنوان مرجع (فصل @sec-ch16). (۴) معیار پذیرش از عدم قطعیت داده و نیاز طرح
    می‌آید (فصل @sec-ch17)، نه از اختلاف دو برنامه منتشرشده که $1.2$ درصد است.
    (۵) مقایسه با محاسبه‌ای که داده ورودی ما را ساخته است آزمون مستقل نیست.
    مثلاً ثابت‌های دوگروهی [EIR]{.ltr} مقدار $k_\infty$ خودشان را با اختلاف
    $[[e:.2f]]$ درصد بازمی‌سازند. این فقط نشان می‌دهد عددها درست وارد
    شده‌اند. (۶) همه این‌ها مقایسه با محاسبه‌اند. صحه‌گذاری اندازه‌گیری لازم
    دارد: $k$ یک آزمایش بحرانی مستند با صفحه‌های سوخت مشابه.""", k1=k["heu"], k2=k["meu"], k3=k["leu"],
            d1=100 * (k["heu"] / a["heu"] - 1),
            d2=100 * (k["meu"] / a["meu"] - 1),
            d3=100 * (k["leu"] / a["leu"] - 1), e=100 * (k_rec / g[7] - 1))
    assert 1.1 < 100 * (a["leu"] / g[7] - 1) < 1.25
    return Exercise(4, text, ans, design=True)


# ======================================================================
# level 5
# ======================================================================
def ex_cell_core():
    h = 0.95                                          # illustrative (text)
    meat, a = meat_anl("leu"), bell_fit()
    k0 = four_factor("leu", meat, bell=a)["k"]
    k1 = four_factor("leu", meat, water_scale=h, bell=a)["k"]
    l0, l1 = leakage(1.0), leakage(h)
    pnl0 = l0["P_FNL"] * l0["P_TNL"]
    pnl1 = l1["P_FNL"] * l1["P_TNL"]
    ln_cell = math.log(k1 / k0)
    ln_core = math.log(k1 * pnl1 / (k0 * pnl0))
    d_core = mk(k1 * pnl1, k0 * pnl0)
    tb, lb = l0["tau"] * l0["B2"], l0["L2"] * l0["B2"]
    t1 = ln_cell / math.log(h)
    t2, t3 = 2 * tb / (1 + tb), lb / (1 + lb)
    lin = (t1 + t2 + t3) * math.log(h)
    # the answer says the two measures differ more than the linearization
    assert abs(ln_core - d_core * 1e-3) > abs(lin - ln_core)
    text = T(r"""چگالی آب قلب کم‌غنا پنج درصد کم می‌شود: $h=0.95$. برنامه
    $k_\infty$ سلول را از $[[k0]]$ به $[[k1]]$ می‌رساند. (الف) از این دو عدد
    می‌توان گفت سلول بیش‌کندشده است؟ به خطای مدل در $k_\infty$ فکر کنید. (ب) با $L_1^2\propto h^{-2}$ و
    $L_2^2\propto h^{-1}$ و کمانش محک، $P_\mathrm{FNL}P_\mathrm{TNL}$ را در هر دو
    چگالی حساب کنید و $\Delta\ln k$ قلب برهنه را به دست آورید. (پ) سه جمله
    @eq-ch09-density-coef را جدا حساب کنید. پیش‌بینی خطی آن با (ب) چقدر فرق
    دارد؟ (ت) همان تغییر را با $\Delta\rho$ هم بنویسید. چرا دو عدد برابر
    نیستند؟""", k0=k0, k1=k1)
    ans = T(r"""(الف) نه. $k_\infty$ فقط یک هزارم بزرگ‌تر شده است و خطای مدل
    چهار درصد است. در شبیه‌سازی مونت‌کارلو $k_\infty$ با چگالی آب در حد خطای
    معیار عوض نمی‌شود. سلول نزدیک بیشینه است. (ب) از $[[p0]]$ به $[[p1]]$ و $\Delta\ln k=[[lc:+.4f]]$. (پ) جمله سلول
    $[[t1:+.3f]]$، نشت سریع $[[t2:+.3f]]$ و نشت حرارتی $[[t3:+.3f]]$، با جمع
    $[[ts:+.3f]]$. پیش‌بینی خطی $[[ts:.3f]]\times\ln0.95=[[li:+.4f]]$ است و
    قدر مطلقش چهار درصد کمتر از مقدار کامل. نشت سریع بزرگ‌ترین جمله است و علامت را تعیین
    می‌کند: قلب کم‌کندشده است. (ت) $\Delta\rho=[[dr:+.1f]]$ میلی‌کا.
    $\Delta\rho=\Delta k/(k_1k_2)$ است و $\Delta\ln k\approx\Delta k/k$. وقتی
    $k$ نزدیک $1.2$ است، اولی کوچک‌تر از دومی است. اختلاف دو کمیت از خطای
    خطی‌سازی بزرگ‌تر است.""", p0=pnl0, p1=pnl1, lc=ln_core, t1=t1, t2=t2,
            t3=t3, ts=t1 + t2 + t3, li=lin, dr=d_core)
    assert round(100 * (1 - lin / ln_core)) == 4, lin / ln_core
    assert 0.0005 < k1 / k0 - 1 < 0.0015, k1 / k0
    return Exercise(5, text, ans)


def ex_loading():
    v = we9_loading.solve()
    pts, (m_top, k_top), (k_heu, _) = v["mc"], v["mc_top"], v["mc_heu"]
    four = [x[2] for x in v["scan"]]
    fuels = dict(v["fuels"])
    # pattern stated in the answer
    assert all(b > a for a, b in zip(four, four[1:]))
    assert k_top < k_heu and max(x[1] for x in pts) < k_heu
    assert v["rho_bm"] < fuels["U3Si2-Al"] < v["rho_top"] < fuels["U-7Mo/Al"]
    text = T(r"""مطالعه‌ای طراحی کنید که بگوید تا کجا می‌توان جرم اورانیم ۲۳۵ را
    در مجموعه سوخت کم‌غنا زیاد کرد. غنا ۲۰ درصد و هندسه صفحه ثابت است. فقط جرم
    و نوع سوخت عوض می‌شوند. اول با برنامه `we9_loading.py` سه ستون $k_\infty$ بر
    حسب جرم را به دست آورید: چهار عامل، چهار عامل با جذب اپی‌ترمال اورانیم ۲۳۵،
    و شبیه‌سازی مونت‌کارلو. هر سه یک روند دارند؟ کدام ستون برای این پرسش قابل
    اعتماد است؟ با اورانیم بیشتر به $k_\infty$ سلول پرغنا می‌رسیم؟ بعد بنویسید
    مطالعه کامل چه متغیرها، چه معیارها و چه داده‌هایی لازم دارد.""")
    ans = T(r"""عددهای مرجع، از مونت‌کارلو: $k_\infty=[[kb:.3f]]$ در ۳۹۰ گرم، با
    چگالی اورانیم $[[n1:.2f]]\ \mathrm{g/cm^3}$؛ بیشینه $[[kt:.3f]]$ نزدیک
    $[[mt:.0f]]$ گرم، با $[[n2:.2f]]\ \mathrm{g/cm^3}$؛ و سلول پرغنا $[[kh:.3f]]$.
    ستون چهار عامل تا ۷۰۰ گرم بالا می‌رود و بیشینه ندارد، چون جذب اپی‌ترمال
    اورانیم ۲۳۵ را نمی‌شمارد و این جذب با جرم اورانیم رشد می‌کند. پس برای این
    پرسش قابل اعتماد نیست. هیچ جرمی به $k_\infty$ سلول پرغنا نمی‌رسد. پاسخ خوب
    این‌ها را هم دارد. (۱) متغیرها: جرم و نوع سوخت، و در مطالعه‌ای بزرگ‌تر
    ضخامت مغز، تعداد صفحه و پهنای کانال آب. (۲) معیارها: $k_\infty$ و طول چرخه
    با سوختگی (فصل @sec-ch14)، بیشینه توان و دمای صفحه (فصل @sec-ch21) و اثر بر
    ارزش پره‌های جاذب (فصل @sec-ch15). اورانیم بیشتر ممکن است با $k_\infty$
    تقریباً برابر، چرخه بلندتری بدهد؛ فقط سوختگی این را نشان می‌دهد. (۳)
    داده‌ها: وضعیت تأیید هر سوخت در تاریخ مطالعه و رفتار آن زیر تابش (فصل
    @sec-ch24). چگالی محک از حد سیلیسید کمتر است و چگالی بیشینه $k_\infty$ از آن
    بیشتر. (۴) دقت: منحنی نزدیک بیشینه بسیار تخت است، پس جای بیشینه را فقط با
    دقت حدود ۵۰ گرم می‌دانیم. (۵) غنا عدد داده‌شده است و روش به دست آوردن آن
    بیرون از دامنه این کتاب است.""", kb=v["mc_bm"], n1=v["rho_bm"], kt=k_top,
            mt=m_top, n2=v["rho_top"], kh=k_heu)
    return Exercise(5, text, ans, design=True)


def build():
    return [ex_generations(), ex_balance(), ex_atoms(),
            ex_eta(), ex_futil(), ex_p(),
            ex_six(), ex_escape(), ex_dancoff(), ex_homog(),
            ex_density(), ex_channel(), ex_validation(),
            ex_cell_core(), ex_loading()]


if __name__ == "__main__":
    write(9, "تکثیر نوترون، فیزیک شبکه و همگن‌سازی",
          "پانزده تمرین، از شمارش چند نسل تا تصمیمی که باید از آن دفاع کنید. "
          "سطح‌های ۱ و ۲ با کاغذ و ماشین‌حساب حل می‌شوند. از سطح ۳ به بعد "
          "برنامه‌های فصل کمکتان می‌کنند. سه تمرین «طراحی باز» یک پاسخ درست "
          "ندارند؛ معیار پاسخ خوب در پیوست @sec-app-g آمده است، کنار پاسخ بقیه. "
          "همه عددها نتیجه آموزشی‌اند، نه مقدار طراحی.",
          build(), [])
