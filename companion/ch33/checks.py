"""Independent checks of Chapter 33 (D-928, D-935(a)): each row says what
DIFFERS between the two routes.  Output: expected/checks.txt and checks.json
(read by gen_tables.py and we11_record.py).  Every row that samples carries
its number of histories n and the relative standard error se of the sampled
quantity; gen_tables.py refuses a sampling row without them (D-938 gate)."""
from __future__ import annotations

import json
import math
import os

import numpy as np

import common as C
from common import m
import l_buildup as lb
import l_duct as ld
import l_klein as lk
import l_narrow as ln
import l_neutron as lnu
import l_sky as ls
import l_slab as lsl
import l_vr as lv
import wall_runs as W
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch33", "expected", "checks.json")
SLAB_N = 400000
LEAD_N = {1: 200000, 2: 200000, 5: 1000000, 10: 2000000}      # histories of one run, wall_runs.py


def f(x, spec):
    return "$" + format(x, spec) + "$"


def pct(x, d=1):
    return f"${100 * x:+.{d}f}$ درصد"


def row(what, diff, basis, indep, what_fa, differs_fa, result_fa, indep_fa, n=None, se=None):
    return {"what": what, "diff": diff, "basis": basis, "indep": indep, "what_fa": what_fa,
            "differs_fa": differs_fa, "result_fa": result_fa, "indep_fa": indep_fa, "n": n, "se": se,
            "sampling": n is not None}


def published_rows():
    """Our buildup factors at 1 MeV against Table 3 of NUREG/CR-5740."""
    pub = m.xs_data()["nureg5740"]["exposure_buildup"]
    nbs = W.load()["nbs"]
    xs = (1, 2, 4, 7, 10)
    out = []
    fa = {"water": "آب", "iron": "آهن", "lead": "سرب", "concrete": "بتن"}
    for med in ("water", "iron", "lead", "concrete"):
        if med == "concrete":
            v = nbs["NBS concrete, 1 MeV"]
            b = {x: v[f"B{x}"] for x in xs}
            se = v["se_B7"] / v["B7"]
            n = 200000 * v["runs"]
        else:
            case = C.load_case(med, 1.0)
            b = {x: float(C.b_at(case, x)) for x in xs}
            se = float(np.interp(7, case["mfp"], case["se"] / case["B"]))
            n = C.reg("mc_settings")["n_hist"]
        d = {x: b[x] / pub[med][1.0][pub["mfp"].index(x)] - 1.0 for x in xs}
        worst = max(d.values(), key=abs)
        out.append(row(
            f"buildup {med} 1 MeV, 1 to 10 mfp, against NUREG/CR-5740", worst,
            f"largest relative difference; MC se at 7 mfp {se:.2%}, {n} histories",
            "independent: " + ("PALLAS transport code" if med == "lead" else "moments method")
            + " and the cross sections of that time against our Monte Carlo",
            f"ضریب انباشت {fa[med]}، $1\\ \\mathrm{{MeV}}$، $X$ از $1$ تا $10$",
            ("حل قطعی معادله ترابرد، با همه فوتون‌های ثانویه" if med == "lead" else "روش گشتاورها")
            + "، در برابر مونت‌کارلوی ما" + ("؛ هر دو با یک ترکیب بتن" if med == "concrete" else ""),
            f"بیشینه اختلاف {pct(worst)}",
            "روش بله؛ داده نه، سطح مقطع‌ها از همان خانواده [XCOM]{.ltr} است" if med == "lead"
            else "روش بله؛ داده قدیمی‌تر از همان مؤسسه", n=n, se=se))
    keep = [(a, b) for a, b in lb.other_energies() if a.split()[0] != "concrete" or "report" in a]
    worst = max((x for _, b in keep for x in b), key=abs)
    d = C.load_case("lead", 0.5)
    se = float(np.interp(10, d["mfp"], d["se"] / d["B"]))
    out.append(row(
        "buildup at 0.5 and 2 MeV, 1 to 10 mfp, against NUREG/CR-5740", worst,
        f"largest relative difference of water, lead and the concrete of the report; MC se of lead 0.5 MeV at 10 mfp {se:.2%}",
        "independent: moments method and PALLAS against our Monte Carlo",
        "ضریب انباشت آب و سرب در $0.5$ و $2\\ \\mathrm{MeV}$ و بتن مرجع در $0.5\\ \\mathrm{MeV}$",
        "همان دو روش منتشرشده در برابر مونت‌کارلوی ما",
        f"بیشینه اختلاف {pct(worst)}", "روش بله؛ داده از همان مؤسسه",
        n=C.reg("mc_settings")["n_hist"], se=se))
    rows_ = lsl.lead_plane()
    x, b, s, p, _, _ = max(rows_, key=lambda q: abs(q[1] / q[3] - 1))
    out.append(row(
        "lead slab, plane beam, 1 MeV, 1 to 10 mfp, against NUREG/CR-5740 Table 3", b / p - 1,
        f"largest relative difference, at {x} mfp; MC se there {s / b:.2%}",
        "independent: published deterministic slab against our Monte Carlo slab",
        "ضریب انباشت پشت دیوار سربی، باریکه موازی، $X$ از $1$ تا $10$",
        "حل منتشرشده همان دیوار و همان باریکه، در برابر مونت‌کارلوی ما",
        f"تا $X=5$ زیر $2.5$ درصد؛ در $X={x}$، {pct(b / p - 1)}",
        "روش بله؛ داده نه، از همان خانواده است", n=LEAD_N[x] * W.load()["leadwall"][f"lead {x}"]["runs"], se=s / b))
    return out


def rows():
    out = []
    mix = max(abs(x[4]) for x in ln.mixture_check())
    out.append(row(
        "XCOM: sum over elements against NIST's own compound table", mix, "max |relative difference|, 6 cases",
        "one evaluation, two ways of adding the elements",
        "ضریب تضعیف جرمی آب و بتن", "جدول ترکیب خود [NIST]{.ltr} در برابر جمع عنصرها با قاعده آمیزه",
        f"بیشینه اختلاف ${100 * mix:.2f}$ درصد", "نه؛ داده یکی است، فقط جمع‌زدن وارسی می‌شود"))
    out += published_rows()
    v = W.load()["slab"]["concrete 4"]
    a = m.slab_buildup(m.make_medium("concrete"), 1.0, [1.0, 2.0, 4.0], n_hist=SLAB_N, first_exit=True)
    d, se = float(a["B"][2]) / v["B"] - 1.0, float(a["se"][2] / a["B"][2])
    out.append(row(
        "wide beam behind 4 mfp of concrete: analog program against weight window", d,
        f"relative difference; analog se {se:.2%}, {SLAB_N} histories",
        "same physics, two transport programs",
        "ضریب انباشت پشت دیوار بتنی $X=4$", "ردیابی آنالوگ در برابر برنامه پنجره وزن",
        f"اختلاف {pct(d)}، خطای معیار ${100 * se:.1f}$ درصد", "نه؛ فیزیک یکی است، فقط برنامه عوض شده است",
        n=SLAB_N, se=se))
    x, bs, ss, bn, sn = lv.estimators()[1]
    se = math.hypot(ss, sn)
    k = W.load()["nee"]["point detector"]["runs"] * 200000
    out.append(row(
        "buildup, concrete 1 MeV, 3 mfp: shell estimator against point detector", bn / bs - 1.0,
        f"relative difference; combined se {se:.2%}, {k} histories",
        "same model, different estimator (the point detector has infinite variance)",
        "ضریب انباشت بتن، $X=3$", "برآوردگر رویداد بعدی در برابر طول مسیر در پوسته",
        f"اختلاف {pct(bn / bs - 1.0)}، خطای معیار ${100 * se:.1f}$ درصد", "نه؛ مدل یکی است، فقط برآوردگر عوض شده است",
        n=k, se=se))
    ref, res = lv.slab_compare()
    w = max((r for r in res if r["method"].startswith("window")), key=lambda r: r["hits"] * (r["se"] < 0.03 * r["T"]))
    se = w["se"] / w["T"]
    n = C.reg("vr_slab")["n_hist"] * w["runs"]
    out.append(row(
        "one-speed slab, 15 mfp: Monte Carlo with a weight window against Chapter 7 S_N", w["T"] / ref - 1.0,
        f"relative difference; MC se {se:.1%}, {n} histories",
        "independent: Monte Carlo against a deterministic discrete-ordinates sweep",
        "عبور از تیغه تک‌سرعتی، $X=15$", "روش جهت‌های گسسته فصل @sec-ch07، بدون نمونه‌گیری تصادفی",
        f"اختلاف {pct(w['T'] / ref - 1.0)}، خطای معیار ${100 * se:.1f}$ درصد", "روش بله؛ سطح مقطع‌ها داده مسئله‌اند",
        n=n, se=se))
    d, single, first, full = ls.run(n_hist=ls.N_HIST)
    se = float(first["se"][0] / first["resp"][0])
    q = float(first["resp"][0] / single[0] - 1.0)
    out.append(row(
        "skyshine 100 m: single-scatter integral against first-collision tally", q,
        f"relative difference; first-collision tally se {se:.2%}, {ls.N_HIST} histories",
        "same model: quadrature against sampling of the same first collision",
        "پراکندگی از آسمان، برخورد اول، $100$ متر", "انتگرال عددی در برابر نمونه‌گیری همان برخورد",
        f"اختلاف {pct(q, 2)}، خطای معیار ${100 * se:.2f}$ درصد", "نه؛ مدل یکی است", n=ls.N_HIST, se=se))
    v = ld.duct()
    s1 = sum(v["one"].values())
    q, se = v["first"] / s1 - 1.0, v["se_first"] / v["first"]
    out.append(row(
        "bent duct, exactly one collision: transport tally against a direct integral", q,
        f"relative difference; tally se {se:.2%}, {v['n']} histories",
        "same model: tests the geometry and the program, not the albedo",
        "مجرای خمیده، فوتون‌هایی که فقط یک بار برخورد کرده‌اند", "انتگرال مستقیم همان یک برخورد در برابر دنبال کردن فوتون‌ها",
        f"اختلاف {pct(q, 1)}، خطای معیار ${100 * se:.1f}$ درصد", "نه؛ مدل یکی است، فقط هندسه و برنامه وارسی می‌شود",
        n=v["n"], se=se))
    wp = 100 * lnu.H_NIST / lnu.SC.WATER["H"]
    a, b = m.sigma_removal(lnu.concrete_fractions(lnu.H_NIST), 2.30), lnu.rsic_fit(2.30, wp)
    out.append(row(
        "removal cross section of the wet concrete: element sum against Eq. 35 of ORNL-RSIC-26", a / b - 1.0,
        "relative difference; the report states its formula as good to about 10 %",
        "a fit to published curves against our sum over elements; the element values are of one family",
        "سطح مقطع زدایش بتن با $2.21$ درصد هیدروژن",
        "فرمولی که گزارش اوک‌ریج از چگالی و مقدار آب ساخته است، در برابر جمع عنصرها",
        f"اختلاف {pct(a / b - 1.0)}", "فرمول بله؛ ضریب عنصرها نه، از همان خانواده است"))
    n = 400000
    c = m.kn_sample_cos(np.full(n, 1.0), np.random.default_rng(12))
    vals = 1.0 / (1.0 + (1.0 / m.ME_C2) * (1.0 - c))
    samp = float(np.mean(vals))
    se = float(np.std(vals, ddof=1) / math.sqrt(n) / samp)
    q = samp / lk.mean_fraction_analytic(1.0) - 1.0
    out.append(row(
        "Klein-Nishina sampler: mean E'/E at 1 MeV against quadrature", q,
        f"relative difference; {n} draws, sampler se {se:.3%}",
        "same formula, sampling against quadrature: tests the sampling code only",
        "میانگین $E'/E$ در $1\\ \\mathrm{MeV}$", "انتگرال عددی همان فرمول کلاین–نیشینا در برابر نمونه‌گیری",
        f"اختلاف {pct(q, 2)}، خطای معیار ${100 * se:.2f}$ درصد", "نه؛ فقط برنامه نمونه‌گیری وارسی می‌شود", n=n, se=se))
    return out


def main():
    rs = rows()
    r = C.Report()
    r.line("Checks of the chapter")
    r.table(["check", "diff", "se"], [[x["what"][:62], x["diff"], x["se"] or 0.0] for x in rs], ["s", "+.2%", ".2%"])
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rs, fh, indent=1, ensure_ascii=False)
    r.save("companion/ch33/expected/checks.txt")


if __name__ == "__main__":
    main()
