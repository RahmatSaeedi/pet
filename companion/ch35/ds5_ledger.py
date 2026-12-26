"""Design studio DS-V, task 7 and the tables: which numbers of Part V do not
agree and why; the data table the reader starts from; the summary table of the
report (chapter 5); the data of two studio figures.

A row of the discrepancy table holds two values, the difference WITH its
percentage base, the cause and the kind of cause:
  basis (one quantity, other inputs), definition (one name, two quantities),
  data (two published numbers), model (two ways of calculating), open (cause
  not found). `tested` is True where the cause was changed ALONE and the
  difference went away; every other cause is the one the owner chapter names.

Writes expected/ds5_ledger.txt, chapters/35/_35-gen-ds5-{inputs,ledger,cdr}.qmd,
diagrams/data/ch35-ds5-year.csv and ch35-ds5-badge.csv.
"""
from __future__ import annotations

import math

import common as c35
import ds5_barrier as BAR
import ds5_dose as D
import ds5_source as S
import near_body as nb
from ds5_lib import R, Report, m_, pct_of, table, val, write_fragment
from homayoun.report import write_csv

SRC = "companion/ch35/ds5_ledger.py"
KIND = {"basis": "پایه", "definition": "تعریف", "data": "داده", "model": "مدل",
        "open": "باز", "none": "—"}
END = "نتیجه آموزشی — مقدار طراحی نیست."
SEP = "؛ "


def pct(x: float) -> str:
    return f"${x:+.1f}$ درصد"


def u(t: str) -> str:
    return f"$\\mathrm{{{t}}}$"


def q(x: float, spec: str, unit: str) -> str:
    """Value and unit in ONE math group, so that they keep their order."""
    return f"${x:{spec}}\\ \\mathrm{{{unit}}}$"


def two_mu() -> dict:
    """Lead for the office with either coefficient; `moved` = the first answer
    with ONLY the coefficient exchanged: it is the second answer."""
    w = S.wall(S.source())
    tot, no = w["Pb"]["mu"], w["mu_nocoh"]
    return dict(tot=w["Pb"]["narrow"] * 10, no=w["narrow_nocoh"] * 10,
                moved=w["Pb"]["narrow"] * 10 * tot / no)


# [start: rows]
def rows() -> list[dict]:
    s, b, g = S.source(), D.bedside(), D.badge()
    c = S.c34
    mu, v = two_mu(), BAR.cyclotron()
    own2, gate2 = c.b_of(2.0, "Pb"), c.m.archer_b(2.0, *c.gate("Pb"))
    hi, lo = (val(32, f"cyclotron.neutron_yield.whole_water_target.{k}")
              for k in ("simulated_high", "measured_high"))
    seven, flow = b["year"]["bare"], b["flow"]["bare"]

    def row(key, q, a, bb, two, diff, why, kind, cure, tested=False):
        return dict(key=key, q=q, a=a, b=bb, two=two, diff=diff, why=why, kind=kind,
                    cure=cure, tested=tested)
    on = "، بر پایه "
    return [
        row("mu", "سرب دیوار دفتر با باریکه باریک، میلی‌متر", mu["tot"], mu["no"],
            f"{m_(mu['tot'], '.1f')} (@sec-ch34-e-curve)؛ {m_(mu['no'], '.1f')} "
            "(ضریب فصل @sec-ch33)", pct(pct_of(mu["no"], mu["tot"])) + on + "عدد اول",
            "اولی ضریب تضعیف کل را دارد و دومی پراکندگی همدوس را کنار گذاشته است. با "
            "عوض کردن همین ضریب، یکی به دیگری می‌رسد", "definition", "write", True),
        row("gate", "عبور باریکه پهن از $20$ میلی‌متر سرب", own2, gate2,
            f"{m_(own2, '.4f')} (@sec-ch34-e-curve)؛ {m_(gate2, '.4f')} (برازش "
            "[GATE]{.ltr})", pct(pct_of(gate2, own2)) + on + "عدد اول",
            "فصل @sec-ch34 دو علت محتمل را جدا آزمود و هیچ‌کدام اختلاف سرب را نساخت",
            "open", "measure"),
        row("near", "نسبت کرما کنار بیمار به کرما کنار چشمه نقطه‌ای", s["f1"], s["f05"],
            f"{m_(s['f1'], '.3f')} در یک متر؛ {m_(s['f05'], '.3f')} در نیم متر "
            "(@sec-ch35-f-workflow)", pct(pct_of(s["f05"], s["f1"])) + on + "عدد یک متر",
            "همان مدل بدن، با فاصله دیگر. بیمار نقطه نیست", "basis", "write", True),
        row("quinn", "آهنگ دز بافت کنار بیمار، یک ساعت پس از تزریق، $112$ سانتی‌متر از محور بدن، برای هر مگابکرل تزریق‌شده، "
            + u("\\mu Gy/h"), 0.067, 0.045,
            "$0.067$ (اندازه‌گیری روی $152$ بیمار؛ میکروسیورت منتشرشده را دز بافت خوانده‌ایم)؛ $0.045$ (مدل ما، وقتی $15$ درصد فعالیت با ادرار رفته است، @sec-ch32-l-patient)",
            "$-33$ درصد" + on + "اندازه‌گیری", f"بدون فرض دفع ادرار، اندازه‌گیری {m_(b['s152'], '.2f')} "
            "برابر مدل است. علت باقی اختلاف آزموده نشده است", "open", "measure"),
        row("badge", "دز سال کارشناس کنار بیمار، بی‌حفاظ، " + u("mSv"), seven, g["q"] * seven,
            f"{m_(seven, '.2f')} (دز مؤثر)؛ {m_(g['q'] * seven, '.1f')} (دزیمتر سینه)",
            f"{m_(g['q'], '.2f')} برابر", "دزیمتر $H_\\mathrm p(10)$ را نشان می‌دهد، نه دز "
            "مؤثر را", "definition", "write"),
        row("patients", "دز سال کارشناس کنار بیمار، بی‌حفاظ، " + u("mSv"), seven, flow,
            f"{m_(seven, '.2f')} (روزی $7$ بیمار)؛ {m_(flow, '.1f')} (روزی ${D.FLOW:.1f}$ "
            "بیمار)", pct(pct_of(flow, seven)) + on + "عدد اول",
            "هفت بیمار ظرفیت یک کارشناس در فصل @sec-ch01 است؛ دومی $18$ بیمار روز "
            "پردیس است، تقسیم بر چهار کارشناس. دز با تعداد بیمار متناسب است", "basis",
            "write", True),
        row("constraint", "قید آموزشی کارشناس، " + u("mSv/a"), b["con"], b["share2"],
            f"{m_(b['con'], '.0f')} (همه پردیس)؛ {m_(b['share2'], '.1f')} (سهم دو بخش)",
            pct(pct_of(b["share2"], b["con"])) + on + "عدد اول",
            "اولی همه پردیس را یک چشمه می‌گیرد؛ دومی سهم آزمایشگاه داغ و بخش جذب و اسکنر "
            "است (@sec-ch35-d-constraint)", "definition", "decide"),
        row("lambda", "طول تضعیف در بتن اتاق سیکلوترون، سانتی‌متر", v["removal"], 14.0,
            f"{m_(v['removal'], '.1f')} ($1/\\Sigma_R$)؛ $14$ ($\\lambda$، "
            "@sec-ch34-g-vault)", pct(pct_of(14.0, v["removal"])) + on + "عدد اول",
            "دو کمیت متفاوت: اولی برای شار نوترون سریع، از سطح مقطع زدایش؛ دومی عددی "
            "آموزشی برای دز نوترون و گامای گیراندازی با هم. اثر هر تفاوت جدا آزموده نشده است", "definition", "write"),
        row("yield", "تعداد نوترون از هدف آب، " + u("s^{-1}\\,\\mu A^{-1}"), hi, lo,
            f"$3.21\\times10^{{10}}$ (شبیه‌سازی)؛ $1.55\\times10^{{10}}$ (بیشترین "
            "اندازه‌گیری)", pct(pct_of(lo, hi)) + on + "شبیه‌سازی",
            "دو عدد منتشرشده؛ فصل @sec-ch32 نمی‌داند کدام درست‌تر است", "data", "measure"),
        row("same", "بیمار در یک متر: نسبت بدن ضربدر سیورت بر گری", s["fb"], s["f1"] * s["ek"],
            f"$0.64\\times1$ (@sec-ch34)؛ $0.621\\times1.03$ (@sec-ch35)", "هیچ",
            "حاصل‌ضرب‌ها یکی‌اند و عامل‌ها نه. این هم‌خوانی هیچ‌کدام از چهار عدد را وارسی "
            "نمی‌کند", "none", "none"),
    ]
# [end: rows]


def inputs() -> list:
    s = S.source()
    w, t, o, b, g = S.wall(s), BAR.thickness(), S.others(), D.bedside(), D.badge()
    wk = R("ch35.workflow")["tasks"]
    av = R("ch35.alara_value")
    f = t["fac"]
    a, be, ga = S.c34.archer("Pb")
    act = [x[1] for x in b["tasks"]["bare"]]
    lab = {"assay": "سنجش سرنگ", "inject": "تزریق", "escort": "همراهی", "position":
           "خواباندن بیمار روی تخت", "release": "کمک در پایان اسکن"}
    j = SEP.join
    zs = sorted(round(x["z"], 2) for x in [g["groups"][k] for k in ("office, no wall", "office, narrow", "office, sheets")] + [g["wall"]["sheets"]])
    out = [
        (1, "ثابت آهنگ کرمای هوای $^{18}\\mathrm F$، " + u("\\mu Gy\\,m^2/(MBq\\,h)"), m_(s["g"], ".4f"), "@sec-ch32-c-gamma"),
        (1, "فعالیت هر بیمار هنگام تزریق", q(s["a0"], ".0f", "MBq"), "@sec-ch34-d-source"),
        (1, "نسبت بدن، یعنی آهنگ کرما کنار بیمار تقسیم بر آهنگ کرما کنار همان فعالیت بدون بدن: در یک متر؛ در نیم متر؛ عدد [TG-108]{.ltr}", j((m_(s["f1"], ".3f"), m_(s["f05"], ".3f"), m_(s["fb"], ".2f"))), "@tbl-ch35-near، @sec-ch34-d-source"),
        (1, "دز مؤثر به کرمای هوا، تابش از جلو", q(s["ek"], ".2f", "Sv/Gy"), "@tbl-ch35-ek"),
        (1, "ضریب میانگین واپاشی در یک ساعت؛ تعداد بیمار یک اتاق جذب در سال", j((m_(s["rt"], ".3f"), m_(s["visits"], ".0f"))), "@sec-ch34-d-source"),
        (1, "چشمه‌های دیگر، بدون دیوار: اتاق اسکن در $1$ متر؛ سلول داغ در $1$ متر؛ انبار پسماند در $1.5$ متر؛ سیکلوترون در $2.3$ متر",
         j((q(o["scan"], ".1f", "mSv/a"), q(o["hotcell"], ".1f", "mGy/h"), q(o["waste"], ".0f", "mSv/a"), "$6950\\ \\mathrm{mSv/h}$")),
         "@sec-ch34-f-suite، @sec-ch32-k-hotcell، @exm-ch34-we6، @sec-ch34-g-vault"),
        (2, "دفتر: فاصله از بیمار؛ هدف طراحی ناحیه ب", j((m_(w["d"], ".1f") + " متر", q(S.c34.P_B, ".1f", "mSv/a"))), "@sec-ch34-c-goal"),
        (2, "ضریب تضعیف کل در $511\\ \\mathrm{keV}$، " + u("cm^{-1}") + ": سرب؛ بتن", j((m_(w["Pb"]["mu"], ".4f"), m_(w["con"]["mu"], ".4f"))), "@sec-ch34-e-curve"),
        (2, "عبور باریکه پهن از سرب: $17.3$؛ $20$ میلی‌متر", j((m_(S.c34.b_of(w["Pb"]["narrow"]), ".4f"), m_(w["Pb"]["b_ref"], ".4f"))), "این کارگاه، با منحنی @sec-ch34-e-curve"),
        (2, "عبور باریکه پهن از $15.1$ سانتی‌متر بتن", m_(S.c34.b_of(w["con"]["narrow"], "concrete"), ".3f"), "این کارگاه، با منحنی @sec-ch34-e-curve"),
        (3, "سه عدد آرچر برای سرب: $\\alpha$ و $\\beta$، " + u("cm^{-1}") + "؛ $\\gamma$ بی‌یکا", j((m_(a, ".3f"), m_(be, ".4f"), m_(ga, ".3f"))), "@eq-ch34-archer"),
        (3, "سرب دیوار دفتر: منحنی فصل @sec-ch34؛ برازش [GATE]{.ltr}", j((m_(t["mm"]["own"], ".1f"), m_(t["mm"]["gate"], ".1f"))) + " میلی‌متر", "@sec-ch34-j6-routes"),
        (3, "یک ورق سرب؛ سربی که دز را به $1/e$ می‌رساند (یک واحد لگاریتم طبیعی)", j((m_(BAR.SHEET, ".1f"), m_(t["slope"], ".1f"))) + " میلی‌متر", "@sec-ch34-i-stack"),
        (3, "ضریب گستردگی بدن در $2.5$ متر؛ ضریب اسکنر سوم", j((m_(f["body"], ".2f"), m_(f["third"], ".1f"))), "@sec-ch34-i-stack"),
        *[(4, f"{lab[k['id']]}: ثانیه؛ متر؛ " + u("MBq"), j((m_(k["seconds"], ".0f"), m_(k["distance_m"], ".2f"), m_(x, ".0f"))),
           "@tbl-ch35-tasks") for k, x in zip(wk, act)],
        (4, "تعداد بیمار هر کارشناس در سال؛ عبور حفاظ سرنگ", j((m_(D.PER_DAY * D.DAYS, ".0f"), m_(R("ch35.workflow")["syringe_shield_transmission"], ".1f"))), "@sec-ch35-f-workflow"),
        (4, "ضریب‌های دفتر: نیمی از وقت؛ $3.2$ متر به جای $2.5$ متر؛ عبور $14$ ورق", j((m_(f["half"], ".2f"), m_(f["dist"], ".2f"), m_(t["over"](t["n"]) * t["B"], ".4f"))), "@sec-ch34-i-stack؛ عبور: این کارگاه"),
        (4, "برای بند (و): بیمار روز هر کارشناس، اگر بیمارهای پردیس برابر تقسیم شوند؛ سهم بیمارهایی که می‌آیند", j((m_(D.FLOW, ".1f"), m_(f["come"], ".2f"))), "@sec-ch01-i-constraints، @sec-ch34-i-stack"),
        (4, "دیوار بتنی سیکلوترون، حساب‌شده با $\\lambda=14$ برای هدف ناحیه الف، $1\\ \\mathrm{mSv/a}$", m_(BAR.cyclotron()["t"], ".1f") + " سانتی‌متر", "@sec-ch34-g-vault"),
        (5, "ارزش پولی دز $\\alpha$؛ ضریب بازیافت سرمایه", j(("$10^5$ واحد پول بر نفر-سیورت", m_(D.worth()["crf"], ".4f"))), "@sec-ch35-f-discrete"),
        (5, "جرم یک ورق سرب در دیواری به سطح $24$ متر مربع", m_(t["sheet_kg"], ".0f") + " کیلوگرم", "@exm-ch34-we12"),
        (6, "انحراف معیار خواندن خالص؛ حد تصمیم $L_C$، " + u("mSv"), j((m_(g["s"], ".4f"), m_(g["lc"], ".4f"))), "@sec-ch35-g-monitor"),
        (6, "خواندن دزیمتر سینه، $H_\\mathrm p(10)$، تقسیم بر دز مؤثر، تابش از جلو", m_(g["q"], ".2f"), "@sec-ch35-c-protect"),
        (6, "خواندن دزیمتر روی دیوار، $H^*(10)$، تقسیم بر کرمای هوا، " + u("Sv/Gy"), m_(D.HSTAR, ".2f"), "@sec-ch34-o-examples"),
        (6, "$\\Phi$ در " + j(m_(z, ".2f") for z in zs) + "؛ $1.645$", j(m_(c35.m.norm_cdf(z), ".3f") for z in zs + [1.645]), "این کارگاه، با تابع @fig-ch35-phi"),
    ]
    assert av["alpha_per_person_Sv"] == 1e5 and abs(s["f05"] - nb.factor(0.5)) < 1e-12
    return out


def cdr() -> list:
    """(where, quantity, value, tag, how sure). (م) computed by the book, (ج)
    a teaching assumption."""
    s = S.source()
    w, t, b, h, wo, g, v = S.wall(s), BAR.thickness(), D.bedside(), D.behind(), D.worth(), D.badge(), BAR.cyclotron()
    j, y, k = SEP.join, b["year"], u("mSv/a")
    src, off, bed, dos = "چشمه", "پشت دیوار", "کنار بیمار", "دزیمتر"
    return [
        (src, "یک ساعت جذب، یک متر از بیمار", q(s["visit"], ".1f", "\\mu Sv"), "(م)", f"در $112$ سانتی‌متر، اندازه‌گیری {m_(b['s152'], '.2f')} برابر مدل بدن است (بدون فرض دفع ادرار)"),
        (off, "همسایه تمام‌وقت دفتر، بدون دیوار", q(w["bare"], ".2f", "mSv/a"), "(م)", "$750$ بیمار در سال، هیچ نوبتی خالی نیست"),
        (off, "هدف طراحی ناحیه ب", q(S.c34.P_B, ".1f", "mSv/a"), "(ج)", "ثبت الزامات حوزه قضایی، خیالی"),
        (off, "ضخامت سرب در حساب، برای هدف ناحیه ب، با سه منحنی", j(m_(t["mm"][x], ".1f") for x in ("gate", "archer", "own")) + " میلی‌متر", "(م)", "علت اختلاف [GATE]{.ltr} معلوم نیست"),
        (off, "دز همسایه تمام‌وقت با $14$ ورق، نسبت به هدف", m_(t["over"](t["n"]), ".2f"), "(م)", f"با گستردگی بدن {m_(t['alone'], '.2f')}؛ با اسکنر سوم هم {m_(t['worst'], '.2f')}"),
        (off, "کارشناس، نیمی از روز در دفتر، پشت $14$ ورق", q(h["year"]["sheets"], ".3f", "mSv/a"), "(م)", "ساعت‌های دفتر و جای میز ممکن است فردا عوض شوند"),
        (bed, "کرمای هوا از هر بیمار، " + u("\\mu Gy") + ": بی‌حفاظ؛ با سه تغییر", j((m_(b["per"]["bare"], ".2f"), m_(b["per"]["all"], ".2f"))), "(م)", "زمان‌ها و فاصله‌ها فرض‌اند"),
        (bed, "دز سال کارشناس، دز مؤثر، " + k + ": بی‌حفاظ؛ با سه تغییر", j((m_(y["bare"], ".2f"), m_(y["all"], ".2f"))), "(م)", f"با هفت بیمار در روز. اگر آهنگ کرما کنار بیمار {m_(b['s152'], '.2f')} برابر مدل باشد، دومی {m_(b['strong'], '.2f')} می‌شود"),
        (bed, "قید آموزشی، " + k + ": همه پردیس؛ سهم دو بخش", j((m_(b["con"], ".0f"), m_(b["share2"], ".1f"))), "(ج)", "عدد معتبر را ثبت الزامات می‌دهد"),
        ("گام بعدی", "بیشترین سرمایه‌ای که $\\alpha=10^5$ توجیه می‌کند: یک ورق دیگر (همسایه تمام‌وقت)؛ حفاظ سرنگ (کارشناس)", j((m_(wo["capital"]["sheet"], ".0f"), m_(round(wo["capital"]["shield"], -2), ".0f"))) + " واحد پول", "(م)", "$\\alpha$ و نرخ تنزیل فرض‌اند"),
        (dos, "احتمال «آشکار شد» در یک ماه: دفتر پشت $14$ ورق؛ بدون هیچ دز", j((m_(g["groups"]["office, sheets"]["seen"], ".3f"), "$0.050$")), "(م)", "نویز خواندن فرض است"),
        ("سیکلوترون", "معادل دز محیطی در سال پشت دیوار $202.9$ سانتی‌متری، " + k + "، اگر $\\lambda$ برابر $14$؛ $15$؛ $16.8$ باشد", j(("$1$", m_(v["l15"], ".1f"), m_(v["l168"], ".0f"))), "(م)", "$\\lambda$ بتن پردیس اندازه‌گیری نشده است"),
    ]


def fragments():
    base = "chapters/35/_35-gen-ds5-"
    write_fragment(base + "inputs.qmd", table(
        ["کار", "کمیت", "مقدار", "کجا ساخته شد؟"],
        [(str(r[0]).translate(str.maketrans("1234567", "۱۲۳۴۵۶۷")),) + r[1:] for r in inputs()],
        "داده‌های کارگاه. از فصل‌ها یا برنامه‌های همین کارگاه خوانده شده‌اند. " + END, "tbl-ch35-ds5-inputs", SRC,
        [":---:", ":--------------", ":-----------", ":-------"]))
    write_fragment(base + "ledger.qmd", table(
        ["کمیت", "دو عدد", "اختلاف", "چرا؟", "گونه"],
        [(x["q"], x["two"], x["diff"], x["why"], KIND[x["kind"]]) for x in rows()],
        "کدام عددهای بخش پنجم با هم نمی‌خوانند؟ هر درصد پایه خود را دارد. " + END, "tbl-ch35-ds5-ledger", SRC,
        [":-----------", ":-------------", ":--------", ":---------------", ":---:"]))
    write_fragment(base + "cdr.qmd", table(
        ["کجا", "کمیت", "مقدار", "منشأ", "چقدر مطمئنیم؟"], cdr(),
        "عددهای اصلی فصل پنج گزارش. (م) یعنی محاسبه‌شده در این کتاب و (ج) یعنی فرض آموزشی. " + END, "tbl-ch35-ds5-cdr", SRC,
        [":------", ":--------------", ":-----------", ":---:", ":------------"]))


def figures():
    b, h, g = D.bedside(), D.behind(), D.badge()
    bars = [("bed_bare", b["year"]["bare"]), ("bed_all", b["year"]["all"]), ("off_none", h["year"]["none"]),
            ("off_narrow", h["year"]["narrow"]), ("off_sheets", h["year"]["sheets"])]
    write_csv("diagrams/data/ch35-ds5-year.csv", ["row", "x", "label"],
              [[-i, f"{v:.4f}", f"{v:.2f}" if v > 0.5 else f"{v:.3f}"] for i, (_, v) in enumerate(bars)])

    def pdf(x, d):
        z = (x - d) / g["s"]
        return math.exp(-z * z / 2) / (g["s"] * math.sqrt(2 * math.pi))
    d1, d2, d3 = g["groups"]["office, sheets"]["month"], g["wall"]["sheets"]["d"], g["wall"]["narrow"]["d"]
    write_csv("diagrams/data/ch35-ds5-badge.csv", ["x", "none", "month", "wall", "narrow"],
              [[f"{x:.4f}"] + [f"{pdf(x, d):.4f}" for d in (0.0, d1, d2, d3)]
               for x in (-0.08 + 0.004 * i for i in range(114))])


def main():
    rs = rows()
    r = Report()
    r.line("DS-V task 7: numbers of Part V that do not agree")
    for x in rs:
        r.kv(f"{x['key']}: first", x["a"], ".5g")
        r.kv("  second", x["b"], ".5g")
        r.line(f"  kind {x['kind']}, cure {x['cure']}, cause tested alone: {'yes' if x['tested'] else 'no'}")
    r.kv("lead with only the coefficient exchanged (mm)", two_mu()["moved"], ".2f")
    for k in KIND:
        r.kv(f"rows of kind {k}", sum(1 for x in rs if x["kind"] == k), "d")
    r.kv("rows of the data table", len(inputs()), "d")
    r.kv("rows of the summary table", len(cdr()), "d")
    r.save("companion/ch35/expected/ds5_ledger.txt")
    fragments()
    figures()


if __name__ == "__main__":
    main()
