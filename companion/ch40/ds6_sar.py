"""Design studio DS-VI, tasks 6 and 7 and the tables: the leaves of one claim,
the pairs of numbers of Part VI that do not agree, the data the reader starts
from, the summary table of report chapter 6.

A row of the discrepancy table: two values, the difference, the cause and the
kind of cause: basis (one quantity, other inputs), definition (one name, two
quantities), open (cause not found). `tested` is True where the studio changed
ONE input itself and saw what the difference did (rows 3, 4, 6, 7); the causes
of rows 2 and 5 are the ones the owner chapter names. Row 5 is the pool volume
and keeps its number (Chapter 48 points at it): 240 m3 is depth times surface,
200 m3 is water, structures and rack take 40 (A-421).

Writes expected/ds6_sar.txt and chapters/40/_40-gen-ds6-{inputs,ledger,cdr}.qmd.
"""
from __future__ import annotations

import ds6_analysis as A
import ds6_pie as P
import model as m40
from ds6_lib import NL, R, Report, mth, pct_of, sci, table, val, write_fragment

SRC = "companion/ch40/ds6_sar.py"
OUT = "companion/ch40/expected/ds6_sar.txt"
END = "نتیجه آموزشی — مقدار طراحی نیست."
KIND = {"basis": "پایه", "definition": "تعریف", "open": "باز", "none": "—"}
SEP = "؛ "
P_LEAF = 0.95
# A leaf is a statement the claim NEEDS and does not contain. What the claim says
# itself ("if the pool holds ...") is a condition; "no loss" is a bound.
LEAVES = [("rods fall", "empty"), ("decay heat", "evidence"),
          ("no leak afterwards", "empty"), ("one temperature", "empty")]
CONDITIONS = ["history and rack", "water at the start", "start temperature"]
BOUND = "no heat leaves the pool"
# the same claim about the MEAN pool temperature needs no mixing
REMOVED = "one temperature"


def u(t: str) -> str:
    return f"$\\mathrm{{{t}}}$"


def q(x, spec: str, unit: str) -> str:
    return f"${x:{spec}}\\ \\mathrm{{{unit}}}$"


def sq(x: float, digits: int, unit: str) -> str:
    """Scientific number with its unit in ONE math group."""
    return sci(x, digits)[:-1] + f"\\ \\mathrm{{{unit}}}$"


# [start: chain]
def chain(leaves=None) -> dict:
    leaves = LEAVES if leaves is None else leaves
    n = len(leaves)
    ps = [P_LEAF] * n
    empty = sum(x == "empty" for _, x in leaves)
    return dict(n=n, empty=empty, product=m40.chain_product(ps),
                bound=1 - n * (1 - P_LEAF), weakest=P_LEAF)


def narrow() -> dict:
    """The claim on the mean temperature: one leaf less."""
    return chain([x for x in LEAVES if x[0] != REMOVED])
# [end: chain]


# [start: rows]
def rows() -> list[dict]:
    f, k, s, o = P.frequencies(), A.pool(), A.states(), A.routes()
    i36, i39 = val(36, "graded.i131_inventory.hrr"), o["A"]
    e2 = P.event()["e2"]["f"]

    def row(key, name, two, diff, why, kind, cure, tested=False):
        return dict(key=key, name=name, two=two, diff=diff, why=why, kind=kind,
                    cure=cure, tested=tested)
    return [
        row("frequency", "بسامد قطع برق شبکه، " + u("a^{-1}"),
            f"{mth(f[37]['f'], '.0f')} (@fig-ch37-freq)؛ {mth(f[38]['f'], '.1f')} (@sec-ch38-g-ie)؛ "
            f"{mth(f[36]['f'], '.1f')} (@sec-ch36-e-states)", "تا ده برابر",
            "سه فرض آموزشی جدا. هیچ‌کدام از سابقه یک شبکه نیامده است", "basis",
            "یک فصل مالک عدد شود؛ سابقه قطعی‌های شبکه"),
        row("iodine", "ید ۱۳۱ در قلب، هنگام خاموشی، " + u("Bq"),
            f"{sci(i36, 2)} (@sec-ch36)؛ {sci(i39, 2)} (@sec-ch39-c2-inventory)",
            f"${pct_of(i39, i36):+.1f}$ درصد، بر پایه عدد اول",
            "به گفته فصل @sec-ch39 نیمی از بازده شکافت است و نیمی از تاریخچه کار", "basis",
            "نوشتن تاریخچه کنار عدد"),
        row("boiling", "زمان رسیدن آب استخر به $100$ درجه، روز",
            f"{mth(k['one'], '.0f')}؛ {mth(k['eq'], '.1f')}؛ {mth(k['full'], '.1f')} (هر سه @tbl-ch36-grace)",
            f"تا {mth(k['one'] / k['full'], '.1f')} برابر",
            "یک چرخه کار؛ قلب تعادلی؛ قلب تعادلی با قفسه پر. هر گام فقط یک ورودی را عوض می‌کند",
            "basis", "نوشتن شرط کنار عدد", True),
        row("two sources", "بسامد قطع شبکه همراه با ناکامی منبع اضطراری، " + u("a^{-1}"),
            f"{sci(e2, 0)} (@fig-ch37-freq)؛ {sci(s['two'], 1)} (از @sec-ch38: $0.2\\times0.0337$)",
            f"{mth(s['two'] / e2, '.1f')} برابر",
            "دو ورودی فرق دارند، در دو جهت. بسامد شبکه $1$ است یا $0.2$. احتمال ناکامی منبع اضطراری "
            f"در فهرست فصل @sec-ch37 برابر ${e2:g}/1={e2 / f[37]['f']:g}$ است و در فصل @sec-ch38 برابر {mth(s['diesel'], '.4f')}: "
            f"$0.2\\times{s['diesel'] / e2:.1f}={s['two'] / e2:.1f}$", "basis",
            "تعریف «منبع اضطراری» و منشأ احتمال ناکامی آن", True),
        row("volume", "حجم استخر، " + u("m^3"),
            f"{mth(k['V'], '.0f')} (آب)؛ {mth(k['V prism'], '.0f')} (سطح ضربدر عمق: $24\\times10$)، هر دو @sec-ch36-e-dec",
            f"${pct_of(k['V prism'], k['V']):+.0f}$ درصد، بر پایه عدد اول",
            f"اولی حجم آب است و دومی حجم هندسی. سازه‌ها و قفسه {mth(k['V prism'] - k['V'], '.0f')} متر مکعب جا "
            f"گرفته‌اند (فرض آموزشی). کسی که $240$ را حجم آب بگیرد، به جای {mth(k['full'], '.1f')} روز "
            f"{mth(k['water 240'], '.1f')} روز می‌نویسد", "definition",
            "نوشتن «آب» یا «هندسی» کنار عدد"),
        row("window", "زمان برای رساندن آب به استخر",
            f"$12$ ساعت (@sec-ch38-v1-data)؛ {mth(k['full'], '.1f')} روز (@sec-ch36-e-history)",
            f"{mth(k['full'] * 2, '.0f')} برابر",
            "اولی فرضی برای خطای انسان است و دومی زمان رسیدن به جوش. اگر فقط این $12$ ساعت را $23.6$ روز بگیریم، "
            f"$q_2$ حدود {mth(-pct_of(s['q2_long'], s['q2']), '.0f')} درصد کم می‌شود",
            "definition", "نوشتن معنای هر زمان", True),
        row("assumption", "اثر تغذیه مدار دوم از همان برق",
            f"{mth(s['q2_power'] / s['q2'], '.0f')} برابر؛ {mth(s['LH_power'] / s['LH'], '.0f')} برابر "
            "(@sec-ch38-g-link)", f"{mth(s['q2_power'] / s['q2'] / (s['LH_power'] / s['LH']), '.1f')} برابر",
            "اولی احتمال ناکامی پس از قطع شبکه است؛ دومی بسامد همه رویدادها با هم، که "
            f"قطع شبکه فقط {mth(100 * s['share'], '.0f')} درصد آن است. هر دو با بازه دوساعته برگشت برق‌اند؛ "
            f"با دوازده ساعت، {mth(s['window'][12.0]['q2x'], '.1f')} و {mth(s['window'][12.0]['LHx'], '.1f')} برابر",
            "definition", "نوشتن نام کمیت و بازه زمانی", True),
        row("route", "نسبت دز راه نشت به راه دودکش، رده " + "[RC1]{.ltr}، $300$ متر",
            f"{mth(o['ratio']['thyroid_inhalation'], '.0f')} (تیروئید)؛ "
            f"{mth(o['ratio']['effective_inhalation'], '.0f')} (دز مؤثر تنفس)؛ "
            f"{mth(o['ratio']['cloud_kerma'], '.2f')} (کرمای ابر)", "تا "
            f"{mth(o['ratio']['effective_inhalation'] / o['ratio']['cloud_kerma'], '.0f')} برابر",
            "سه کمیت‌اند. فیلتر ید را نگه می‌دارد و گاز نجیب را نه", "definition",
            "نوشتن نام کمیت"),
        row("same", "زمان رسیدن به جوش، قلب یک‌چرخه‌ای، روز",
            f"{mth(k['one'], '.0f')} (@sec-ch36-e-dec)؛ {mth(k['one'], '.0f')} (@sec-ch37-i-sink)", "هیچ",
            "فصل @sec-ch37 همان عدد را از فصل @sec-ch36 می‌خواند. این هم‌خوانی چیزی را وارسی نمی‌کند",
            "none", "—"),
        row("hand", "زمان برای باز کردن مسیر دستی گردش طبیعی، وقتی دریچه بسته مانده، دقیقه",
            f"$90$ (@sec-ch38-v1-data)؛ {mth(A.clock()['reversal'] / 60, '.0f')} تا صفر شدن جریان (@sec-ch37-i-sbo)",
            f"{mth(90 * 60 / A.clock()['reversal'], '.0f')} برابر",
            "اولی زمانی است که مدل به کارکنان داده؛ دومی لحظه‌ای است که راه گرما بسته می‌شود. میان این دو "
            f"بر سر سوخت چه می‌آید؟ حساب نشده است. با $30$ دقیقه به جای $90$، $q_2$ حدود {mth(s['hand'][30.0]['q2x'], '.0f')} "
            "برابر می‌شود", "open", "محاسبه دمای سوخت با دریچه بسته"),
    ]
# [end: rows]


def inputs() -> list:
    f, k, c, s, o = P.frequencies(), A.pool(), A.clock(), A.states(), A.routes()
    e, x = P.event(), A.earliest()
    b = R("ch37.freq_bins")
    j = SEP.join
    v, i = o["vented"], o["isolated"]
    rr = k["row"]
    three = ("one", "eq", "full")
    return [
        (1, "ردیف‌های برق در فهرست رویدادها، " + u("a^{-1}") + ": قطع برق شبکه؛ همان همراه با ناکامی منبع اضطراری",
         j((mth(e["e1"]["f"], ".0f"), mth(e["e2"]["f"], "g"))), "@fig-ch37-freq"),
        (1, "مرز پایین بسامد، " + u("a^{-1}") + ": رویداد عملیاتی پیش‌بینی‌شده؛ حادثه مبنای طراحی",
         j((sci(b["aoo_min_per_a"], 0), sci(b["dba_min_per_a"], 0))), "@sec-ch37-c-class"),
        (2, "بسامد قطع برق شبکه، " + u("a^{-1}") + ": فصل ۳۷؛ فصل ۳۸؛ فصل ۳۶",
         j(mth(f[c_]["f"], g) for c_, g in ((37, ".0f"), (38, ".1f"), (36, ".1f"))),
         "@fig-ch37-freq، @sec-ch38-g-ie، @sec-ch36-e-states"),
        (2, "تعداد رویدادهای فهرست؛ جمع بسامدشان", j((mth(e["n"]), q(e["total"], ".4f", "a^{-1}"))),
         "@fig-ch37-freq"),
        (3, "ثابت زمانی پمپ با چرخ‌طیار، در $1/(1+t/\\tau)$؛ جریانی که فرمان خاموشی می‌دهد",
         j((q(c["tau"], ".1f", "s"), "$0.85$ جریان عادی")), "@sec-ch37-i-sbo"),
        (3, "صفر شدن جریان قلب؛ قله دوم دمای سوخت", j((q(c["reversal"], ".0f", "s"),
         f"${c['peak2']:.1f}\\ ^\\circ\\mathrm C$")), "@sec-ch37-i-sbo"),
        (3, "آب استخر؛ دمای آغاز؛ دمای پایان", j((q(k["M"] / 1e3, ".1f", "t"), "$38\\ ^\\circ\\mathrm C$",
         "$100\\ ^\\circ\\mathrm C$")), "@sec-ch36-e-dec"),
        (3, "گرمای واپاشی قلب یک‌چرخه‌ای، یک ساعت پس از خاموشی", q(rr["one"]["P1h"] / 1e3, ".0f", "kW"),
         "@sec-ch22-d-pool"),
        (3, "گرمای واپاشی در روز ۳۰، " + u("kW") + ": یک چرخه؛ قلب تعادلی؛ همان با قفسه پر",
         j(mth(rr[n]["P30"] / 1e3, ".1f") for n in three), "@tbl-ch36-grace"),
        (3, "انرژی واپاشی تا روز ۳۰، " + u("GJ") + "، به همان ترتیب",
         j(mth(rr[n]["E30"] / 1e9, ".1f") for n in three), "@tbl-ch36-grace"),
        (3, "ضریب آموزشی اتلاف گرما از استخر؛ گرمای واپاشی در روز ۱۷، روز بیشترین دما (قلب تعادلی، قفسه پر)",
         j((q(k["UA"] / 1e3, ".1f", "kW/K"), q(k["P hottest"] / 1e3, ".1f", "kW"))),
         "@sec-ch36-e-history"),
        (3, "آهنگ گرم شدن استخر در توان کامل", q(val(37, "sink.pool_heating_rate_10MW_K_h"), ".1f", "K/h"),
         "@sec-ch37-i-sink"),
        (4, "احتمال ناکامی خاموشی، $q_1$؛ احتمال ناکامی برداشت گرما پس از قطع شبکه، $q_2$",
         j((sci(s["q1"], 2), sci(s["q2"], 2))), "@tbl-ch38-etsum"),
        (4, "بسامد [LH]{.ltr} از دو رویداد آغازگر دیگر با هم", sq(s["LH"] - s["lh"], 2, "a^{-1}"),
         "@tbl-ch38-etsum"),
        (4, "احتمال سه رویداد پایه: شبکه تا دو ساعت برنمی‌گردد؛ مولد دیزل کار نمی‌کند؛ آب تا دوازده ساعت به استخر نمی‌رسد",
         j((mth(s["norec"], ".3f"), mth(s["diesel"], ".4f"), mth(s["makeup"], ".5f"))), "@tbl-ch38-basic"),
        (4, "زمانی که این مدل وقت داده است: برای برگشتن شبکه (ثابت زمانی برگشت $\\tau_g$)؛ برای رساندن آب",
         j((f"$2\\ \\mathrm{{h}}$، $\\tau_g={s['tau']:.0f}\\ \\mathrm{{h}}$", "$12\\ \\mathrm{h}$")), "@tbl-ch38-inputs"),
        (5, "ید ۱۳۱ در قلب؛ سهم یک مجموعه؛ کسر رهایش از سوخت؛ کسر گذشته از آب",
         j((sq(o["A"], 1, "Bq"), mth(o["share"], ".2f"), mth(o["fr"], ".2f"), mth(1 / o["keep"], ".2f"))),
         "@tbl-ch39-nine"),
        (5, "کسر بیرون‌رفته از هوای تالار: دودکش، با فیلتر؛ نشت، بی‌فیلتر",
         j((mth(v["out"], ".4f"), mth(i["out"], ".3f"))), "@sec-ch39-d4-confine"),
        (5, "غلظت به ازای رهایش واحد در $300$ متر، " + u("s/m^3") + ": دودکش؛ نشت",
         j((sci(v["chi"], 2), sci(i["chi"], 2))), "@tbl-ch39-ratio"),
        (5, "آهنگ تنفس؛ دز مؤثر هر بکرل ید ۱۳۱", j((sq(o["br"], 2, "m^3/s"), sq(o["e"], 1, "Sv/Bq"))),
         "@tbl-ch39-nine"),
        (5, "کرمای ابر در $300$ متر، " + u("\\mu Gy") + ": دودکش؛ نشت",
         j((mth(v["cloud_kerma"] * 1e6, ".1f"), mth(i["cloud_kerma"] * 1e6, ".1f"))), "@sec-ch39-i2-cloud"),
        (5, "دز مؤثر تنفس همه یدها در $300$ متر، " + u("\\mu Sv") + ": دودکش؛ نشت",
         j((mth(v["effective_inhalation"] * 1e6, ".2f"), mth(i["effective_inhalation"] * 1e6, ".0f"))),
         "@sec-ch39-i-inhal"),
        (6, "همان زمان با داده دوم گرمای واپاشی (قلب تعادلی، قفسه پر)؛ توان هنگام رسیدن به $100$ درجه",
         j((q(x["second"], ".1f", "d"), q(k["P100"] / 1e3, ".1f", "kW"))), "@sec-ch36-e-history"),
        (6, "گرمای سزیم ۱۳۴ در قلب و قفسه، که در شبکه فصل @sec-ch22 نیست: برآورد این کارگاه، کمینه و بیشینه",
         f"${x['cs']['low']['all'] / 1e3:.2f}$ تا " + q(x["cs"]["high"]["all"] / 1e3, ".2f", "kW"), "@sec-ch32-i-spent"),
        (6, "احتمال فرضی درست بودن هر برگی که شاهد دارد", mth(P_LEAF, ".2f"), "@sec-ch40-e-chain"),
    ]


def cdr() -> list:
    f, k, s, o, g = P.frequencies(), A.pool(), A.states(), A.routes(), P.coverage()
    j = SEP.join
    v, i = o["vented"], o["isolated"]
    return [
        ("چند بار؟", "بسامد قطع برق شبکه", f"{mth(f[36]['f'], '.1f')} تا {mth(f[37]['f'], '.0f')} در سال", "(ج)",
         "سه فرض در سه فصل"),
        ("چند بار؟", "سهم این رویداد از فهرست: از تعداد؛ از بسامد",
         j((mth(100 * g["events"], ".1f") + " درصد", mth(100 * g["freq"], ".0f") + " درصد")), "(م)",
         f"با بسامد $0.2$ یا $0.1$، سهم دوم {mth(100 * g['freq38'], '.0f')} یا {mth(100 * g['freq36'], '.0f')} درصد است"),
        ("چه مدت؟", "زمان رسیدن آب به $100$ درجه، بی‌اتلاف، از $38$ درجه: قلب تعادلی؛ همان با قفسه پر",
         j((mth(k["eq"], ".1f") + " روز", mth(k["full"], ".1f") + " روز")), "(م)",
         "میله‌ها افتاده‌اند، آب نشت نمی‌کند و همه آب یک دما دارد. عدد ادعا $22$ روز است"),
        ("چه مدت؟", "بیشترین دمای آب با اتلاف $0.8\\ \\mathrm{kW/K}$، قفسه پر",
         f"${k['row']['full']['loss'][1]:.0f}\\ ^\\circ\\mathrm C$", "(م)", "ضریب اتلاف فرض ماست و اندازه‌گیری نشده؛ جرم آب ثابت گرفته شده است"),
        ("با هم؟", "ناکامی خاموشی پس از قطع شبکه، [UT]{.ltr}", sq(s["ut"], 1, "a^{-1}"), "(م)", "بسامد شبکه $0.2$"),
        ("با هم؟", "ناکامی برداشت گرما در $24$ ساعت اول پس از قطع شبکه، [LH]{.ltr}: مدار دوم با برق جدا؛ با همان برق و بازه $2$ ساعت برای برگشت آن؛ با بازه $12$ ساعت",
         j((sci(s["lh"], 1), sci(s["lh_power"], 1), sq(s["window"][12.0]["lh"], 1, "a^{-1}"))), "(م)",
         "نقشه برق نداریم و زمان مجاز این کارکرد را نمی‌دانیم"),
        ("چه بیرون می‌آید؟", "دز مؤثر تنفس، رده [RC1]{.ltr}، $300$ متر، " + u("\\mu Sv") + ": دودکش؛ نشت",
         j((mth(v["effective_inhalation"] * 1e6, ".2f"), mth(i["effective_inhalation"] * 1e6, ".0f"))), "(م)",
         "سناریوی فصل ۳۹. به این رویداد وصل نشده است"),
        ("چه بیرون می‌آید؟", "کرمای ابر، همان رده و فاصله، " + u("\\mu Gy") + ": دودکش؛ نشت",
         j((mth(v["cloud_kerma"] * 1e6, ".1f"), mth(i["cloud_kerma"] * 1e6, ".1f"))), "(م)", "همان"),
    ]


def main():
    c, w, rs = chain(), narrow(), rows()
    r = Report()
    r.line("DS-VI task 6: the claim on the pool and its leaves")
    r.table(["leaf", "today"], [list(x) for x in LEAVES], ["s", "s"])
    for x in CONDITIONS:
        r.kv("condition, written in the claim", x)
    r.kv("bound", BOUND)
    r.kv("leaves / without evidence", f"{c['n']} / {c['empty']}")
    r.kv(f"all at {P_LEAF}: product", c["product"], ".3f")
    r.kv("all at 0.95: lower bound", c["bound"], ".2f")
    r.kv("with an empty leaf", f"between 0 and {c['weakest']}")
    r.kv("claim on the mean temperature: leaves / empty", f"{w['n']} / {w['empty']}")
    r.kv("  product, lower bound", f"{w['product']:.3f}, {w['bound']:.2f}")
    r.kv("six leaves, eight leaves: product and bound",
         "; ".join(f"{P_LEAF ** n:.2f} {1 - n * (1 - P_LEAF):.2f}" for n in (6, 8)))
    r.line()
    r.line("DS-VI task 7: pairs of numbers and the kind of cause")
    r.table(["row", "kind", "one input changed here"], [[x["key"], x["kind"], "yes" if x["tested"] else "no"] for x in rs],
            ["s", "s", "s"])
    r.save(OUT)
    n = ["۱", "۲", "۳", "۴", "۵", "۶", "۷", "۸", "۹", "۱۰"]
    write_fragment("chapters/40/_40-gen-ds6-inputs.qmd", table(
        ["کار", "کمیت", "مقدار", "کجا ساخته شد؟"],
        [[n[a - 1], b, d, e] for a, b, d, e in inputs()],
        "داده‌های شش کار اول، به ترتیب کارها. " + END, "tbl-ch40-ds6-inputs", SRC,
        [":---:", ":--------------", ":-----------", ":-------"]))
    write_fragment("chapters/40/_40-gen-ds6-ledger.qmd", table(
        ["", "کمیت", "عددها و جایشان", "اختلاف", "علت", "گونه", "چه چیزی روشنش می‌کند؟"],
        [[n[a], x["name"], x["two"], x["diff"], x["why"], KIND[x["kind"]], x["cure"]] for a, x in enumerate(rs)],
        "عددهای بخش ششم که یک نام دارند و یکی نیستند، و یک هم‌خوانی که وارسی نیست. " + END,
        "tbl-ch40-ds6-ledger", SRC,
        [":-:", ":-------", ":------------", ":------", ":---------------", ":----:", ":-------"]))
    write_fragment("chapters/40/_40-gen-ds6-cdr.qmd", table(
        ["پرسش", "کمیت", "مقدار", "منشأ", "شرط"], [list(x) for x in cdr()],
        "عددهای اصلی فصل شش گزارش طراحی مفهومی. (م) یعنی محاسبه‌شده در این کتاب و (ج) یعنی فرض آموزشی. " + END,
        "tbl-ch40-ds6-cdr", SRC, [":-----", ":------------", ":--------", ":---:", ":----------"]))


if __name__ == "__main__":
    main()
