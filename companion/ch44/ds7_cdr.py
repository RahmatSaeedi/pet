r"""DS-VII tables: inputs, layouts with a price, break-even values, disagreements, and the
summary of section 7. Writes _44-gen-ds7-{weights,inputs,price,orders,turn,ledger,cdr}.qmd and ds7_cdr.txt."""
import ds7_lib as d
from ds7_lib import M

SRC = "companion/ch44/ds7_cdr.py"
END = "نتیجه آموزشی — مقدار طراحی نیست."


def pc(x: float) -> str:
    """A relative change in whole per cent, signed."""
    return M(f"{100 * x:+.0f}") + " درصد"


def weights() -> str:
    a, b, _ = d.top()
    U, w = d.rank()[2], d.cells()[2]
    nm = ["زمین‌لرزه", "سیل", "جمعیت", "فاصله تا آب", "فاصله تا جاده"]
    return d.table(["معیار", "وزن", "امتیاز خانه یک منهای خانه دو"],
                   [[nm[i], M(w[i], ".2f"), M(U[a, i] - U[b, i], "+.3f")] for i in range(5)],
                   "وزن‌ها و اختلاف امتیازها برای کار ۱؛ همان عددهای @tbl-ch42-mcda با یک رقم بیشتر. " + END, "tbl-ch44-ds7-data1", SRC, [":--", "--:", "--:"])


def inputs() -> str:
    F, h = d.cells()[1], d.handed()
    a, b, c = d.top()
    x, t = d.land(), d.route()
    U = d.rank()
    kept = ~(U[1] < -1)
    lo, hi = F[kept, 0].min(), F[kept, 0].max()
    c1, c2 = d.capacity_ratio()
    air = d.val(42, "aircraft.impact_frequency_total")
    rows = [
        ["۱", "شتاب خانه یک؛ خانه دو ($g$)", f"{M(F[a, 0], '.3f')}؛ {M(F[b, 0], '.3f')}", "برنامه درس @sec-ch42-h-mcda"],
        ["۱", "کمترین و بیشترین شتاب در پنجاه خانه‌ای که دو شرط را دارند، $A_{\\min}$؛ $A_{\\max}$ ($g$)", f"{M(lo, '.3f')}؛ {M(hi, '.3f')}", "برنامه همان درس"],
        ["۱", "ارتفاع بالای تراز سیل، خانه یک؛ دو؛ سه (متر)", "؛ ".join(M(F[k, 1], ".2f") for k in (a, b, c)), "برنامه همان درس"],
        ["۱", "دو شرط ساختگی: بیشترین شتاب ($g$)؛ کمترین ارتفاع بالای تراز سیل (متر)", f"{M(d.cells()[3]['excl_pga_g'])}؛ {M(d.cells()[3]['excl_flood_m'], '.0f')}", "@sec-ch42-h-mcda"],
        ["۲", "شتاب با دوره بازگشت $475$؛ $2475$؛ $10\\,000$ سال ($g$)",
         "؛ ".join(M(v, ".3f") for v in (h["a475"], h["a2475"], h["a1e4"])), "@sec-ch42-d-curve"],
        ["۲", "تراز سیل صدساله؛ ده‌هزارساله، با توزیع گامبل (متر)", f"{M(h['z100'], '.2f')}؛ {M(h['z1e4'], '.2f')}", "@sec-ch42-u-handover"],
        ["۲", "تراز ده‌هزارساله با قانون واقعی رودخانه ساختگی (متر)", M(h["truth"], ".2f"), "@sec-ch42-e-extrap"],
        ["۲", "باد پنجاه‌ساله (متر بر ثانیه)؛ ضریب تندباد سه‌ثانیه‌ای", f"{M(h['v'], '.1f')}؛ {M(d.val(42, 'wind.gust_factor_3s'), '.3f')}", "@sec-ch42-f-wind"],
        ["۲", "میانه ظرفیت تقسیم بر سطح طراحی، برای بسامد خرابی $10^{-5}$ در سال، با دو منحنی خطر", f"{M(c1, '.1f')}؛ {M(c2, '.2f')}",
         "@sec-ch41-d-seismic؛ @sec-ch41-d-closed"],
        ["۲", "بسامد برخورد تصادفی هواپیما ($\\mathrm{a^{-1}}$)؛ فشار اضافی موج انفجار تصادفی تانکر در $400$ متری (کیلوپاسکال)",
         f"{M(f'{air * 1e7:.1f}' + chr(92) + 'times10^{-7}')}؛ {M(d.val(42, 'blast.Ps_at_site'), '.1f')}", "@sec-ch42-g-aircraft؛ @sec-ch42-g-blast"],
        ["۳", "جمع ردپا؛ ردپای تصویربرداری ($\\mathrm{m^2}$)", f"{M(f'{x['F']:,.0f}'.replace(',', chr(92) + ','))}؛ {M(x['foot']['T'], '.0f')}", "@tbl-ch43-space"],
        ["۳", "نسبت زمین به ردپا؛ طول گام جدول پردیس", f"{M(x['ratio'])}؛ {M(d.R('ch43.units')['pitch_m'])} متر", "@sec-ch43-h1-space؛ @sec-ch43-e4-campus"],
        ["۳", "مساحت برای هر اسکنر تازه ($\\mathrm{m^2}$)", M(x["add"]), "@sec-ch43-h3-options"],
        ["۵", "نیم‌یوغ: طول؛ پهنا (متر)", f"{M(t['yL'], '.1f')}؛ {M(t['yw'], '.1f')}", "@sec-ch44-g-route"],
        ["۵", "درپوش: ضخامت؛ پهنا (متر)", f"{M(t['t'], '.2f')}؛ {M(t['pw'], '.1f')}", "@sec-ch44-g-route"],
        ["۵", "راهرو؛ جای آزاد هر سو (متر)", f"{M(t['a'], '.1f')}؛ {M(t['c'], '.2f')}", "@sec-ch44-g-route"],
        ["۵", "هزینه سه راه توسعه در سه سناریو", "جدول درس", "@tbl-ch43-three"],
    ]
    return d.table(["کار", "کمیت", "مقدار", "از کجا آمده است؟"], rows,
                   "ورودی‌های کارگاه. همه از فصل‌های این بخش می‌آیند و همه آموزشی‌اند. داده‌های کار ۴ در خود آن کار است.", "tbl-ch44-ds7-inputs", SRC,
                   [":---:", ":--------------", ":---------", ":-------"], [8, 48, 22, 22])


def price() -> str:
    P, J, N = d.zoned()
    L = d.layouts()
    rows = []
    for k, (q, i) in enumerate(d.price_steps(J, N)):
        rows.append([M(f"Z_{k + 1}"), M(J[i], ".1f"), M(N[i], ".0f"), *[f"$\\mathrm{{{x}}}$" for x in d.name(P[i]).split("/")]])
    m = L["m"]
    rows.append([M("B"), M(m.travel_cost(L["B"]), ".1f"), M(m.crossing_counts(m.route_all(L["B"]))[0], ".0f"),
                 *[f"$\\mathrm{{{''.join(x)}}}$" for x in m.grid_from_perm(L["B"])]])
    return d.table(["نام", "هزینه سفر $J$", "امتیاز تقاطع $N_x$", "ردیف شمال", "ردیف وسط", "ردیف جنوب"], rows,
                   "پنج چیدمان با منطقه‌بندی، و چیدمان طراح ($B$). حرف‌های هر ردیف را از چپ به راست بخوانید: از غرب به شرق. حرف‌ها همان نشانه‌های @tbl-ch43-units‌اند. " + END,
                   "tbl-ch44-ds7-price", SRC, [":-:", "--:", "--:", ":-:", ":-:", ":-:"], [10, 20, 22, 16, 16, 16])


def orders() -> str:
    rows = []
    for q in d.R("ds7.layout_price")["q_list"]:
        o = d.by_order(q)
        rows.append([M(q, ".0f"), M(o["kinds"]), *[M(100 * o["share"][k], ".0f") for k in ("TA", "Pmid", "RP")]])
    c = o["chance"]
    rows.append(["همه $864$ چیدمان", "–", *[M(100 * c[k], ".0f") for k in ("TA", "Pmid", "RP")]])
    return d.table(["قیمت $q$", "تعداد چیدمان‌های برنده متفاوت", "تصویربرداری کنار اداری (٪)", "فرآوری در ردیف وسط (٪)", "رآکتور کنار فرآوری (٪)"], rows,
                   "برای هر قیمت، چیدمان برنده را با هر یک از $720$ ترتیب انتخاب مسیر پیدا کردیم. سه ستون آخر می‌گوید در چند درصد این ترتیب‌ها، چیدمان برنده آن رابطه را دارد. سطر آخر چیز دیگری است: در چند درصد خود $864$ چیدمان مجاز، آن رابطه برقرار است. " + END,
                   "tbl-ch44-ds7-orders", SRC, [":-:", ":-:", ":-:", ":-:", ":-:"], [20, 20, 20, 20, 20])


def turns() -> list:
    """(choice, input, today, break-even, relative change or None, note)."""
    _, F, w, _ = d.cells()
    a, b, _ = d.top()
    wt = [d.weight_turn(i) for i in range(5)]
    p = d.datum_turn(0, a, 1)
    mg, rd, lm = d.datum_turn(1, a, -1), d.datum_turn(4, a, 1), d.limit_turn("pga")
    x, t = d.land(), d.route()
    P, J, N = d.zoned()
    q0 = d.R("ds7.layout_price")["q_example"]
    q1 = d.price_steps(J, N)[-1][0]
    qm = next(q for q, i in d.price_steps(J, d.best_streets()["zoned"]) if not d.relations(P)["Pmid"][i])
    sc = d.R("ch43.expansion_costs")["modular_extra_fraction"]
    st = d.surcharge_turn()
    g = d.growth()
    return [
        ("cell", "pga", F[a, 0], p[1], p[0]),
        ("cell", "margin", F[a, 1], mg[1], mg[0]),
        ("cell", "road", F[a, 4], rd[1], rd[0]),
        ("cell", "limit", d.cells()[3]["excl_pga_g"], lm[0], lm[1]),
        ("cell", "w_flood", w[1], wt[1][0], wt[1][0] / w[1] - 1),
        ("cell", "w_access", w[4], wt[4][1], wt[4][1] / w[4] - 1),
        ("cell", "w_water", w[3], wt[3][1], wt[3][1] / w[3] - 1),
        ("cell", "w_seismic", w[0], wt[0][1], wt[0][1] / w[0] - 1),
        ("land", "ratio", x["ratio"], x["turn"], x["turn"] / x["ratio"] - 1),
        ("layout", "q", q0, q1, q1 / q0 - 1),
        ("layout", "q_mid", q0, qm, qm / q0 - 1),
        ("route", "yoke", t["yw"], t["yw_turn"], t["yw_turn"] / t["yw"] - 1),
        ("route", "clearance", t["c"], t["c_turn"], t["c_turn"] / t["c"] - 1),
        ("growth", "surcharge", sc, st, st / sc - 1),
        ("growth", "place", 0.0, g["provision"] - g["modular"], None),
    ]


def turn() -> str:
    T = {k[1]: k for k in turns()}
    o = d.by_order(d.R("ds7.layout_price")["q_example"])
    n = d.growth_tests()
    assert all(k[2] for k in n)
    v = lambda k, s, u="": f"{M(T[k][2], s)}{u}"  # noqa: E731
    z = lambda k, s, u="": f"{M(T[k][3], s)}{u}"  # noqa: E731
    two, three, corr = "خانه یک، نه خانه دو", "خانه یک، نه خانه سه", "راهروی $1.8$ متری برای نیم‌یوغ کم است"
    rows = [
        ["۱", two, "شتاب زمین در خانه یک", v("pga", ".3f", " $g$"), z("pga", ".3f", " $g$"), pc(T["pga"][4])],
        ["۱", two, "وزن سیل", v("w_flood", ".2f"), z("w_flood", ".2f"), pc(T["w_flood"][4])],
        ["۱", three, "ارتفاع خانه یک بالای تراز سیل", v("margin", ".2f", " متر"), z("margin", ".2f", " متر"), pc(T["margin"][4])],
        ["۱", two, "فاصله خانه یک تا جاده", v("road", ".1f", " کیلومتر"), z("road", ".1f", " کیلومتر"), pc(T["road"][4])],
        ["۱", two, "وزن فاصله تا جاده", v("w_access", ".2f"), z("w_access", ".2f"), pc(T["w_access"][4])],
        ["۱", two, "حد شتاب در شرط حذف", v("limit", ".2f", " $g$"), z("limit", ".3f", " $g$"), pc(T["limit"][4])],
        ["۱", two, "بالا آمدن یکسان تراز سیل در همه خانه‌ها", "$0$", "هیچ‌جا، تا $4.6$ متر", "–"],
        ["۳", "جدول سه در سه، با رآکتور، در زمین جا می‌شود", "نسبت زمین به ردپا", v("ratio", ".1f"), z("ratio", ".1f"), pc(T["ratio"][4])],
        ["۴", "چیدمان $Z_5$، نه $Z_4$", "قیمت $q$ هر امتیاز تقاطع", v("q", ".0f"), z("q", ".1f"), pc(T["q"][4])],
        ["۴", "چیدمان $Z_5$", "ترتیب انتخاب مسیر جریان‌ها", "ترتیب فصل ۴۳", f"در {M(o['n'] - o['same'])} ترتیب از $720$ ترتیب", "–"],
        ["۴", "تصویربرداری کنار اداری", "قیمت $q$؛ روش انتخاب مسیر", "", "هیچ‌جا، در آنچه آزمودیم", "–"],
        ["۴", "فرآوری در ردیف وسط", "قیمت $q$، با بهترین مسیرها", v("q_mid", ".0f"), z("q_mid", ".1f"), pc(T["q_mid"][4])],
        ["۵", corr, "پهنای نیم‌یوغ", v("yoke", ".2f", " متر"), z("yoke", ".2f", " متر"), pc(T["yoke"][4])],
        ["۵", corr, "جای آزاد هر سو", v("clearance", ".2f", " متر"), z("clearance", ".3f", " متر"), pc(T["clearance"][4])],
        ["۵", "ماژولار، سپس آماده، سپس دیر", "هر ورودی هزینه، جداگانه؛ زمین بی‌هزینه", "", f"هیچ‌جا، تا {M(chr(92) + 'pm50')} درصد", "–"],
        ["۵", "ماژولار، نه آماده", "اختلاف هزینه زمین دو راه", "$0$", f"{M(T['place'][3], '.2f')} میلیون", "–"],
    ]
    return d.table(["کار", "انتخاب", "کدام ورودی عوض شد؟", "امروز", "انتخاب کجا عوض می‌شود؟", "تغییر لازم"], rows,
                   "برگه نهایی: هر انتخاب، ورودی‌ای که عوض کردیم، و مقدار سربه‌سر آن. در هر سطر فقط یک ورودی عوض شده است. تغییر لازم، درصد مقدار امروز است. " + END,
                   "tbl-ch44-ds7-turn", SRC, [":-:", ":-----", ":------", ":---", ":-----", ":---"], [6, 25, 24, 13, 19, 13])


def ledger() -> str:
    h, x = d.handed(), d.land()
    F = d.cells()[1]
    a = d.top()[0]
    c1, c2 = d.capacity_ratio()
    n = d.R("ds7.weight_draws")
    s = [d.draws(k, n["n"])[0] for k in n["concentrations"]]
    q = d.R("ds7.layout_price")["q_example"]
    P, J, Nz = d.zoned()
    z5 = d.price_steps(J, Nz)[-1][1]
    op = d.best_streets()["order_prices"]
    rows = [
        ["۱", "شتاب زمین ساختگاه", f"{M(F[a, 0], '.3f')} $g$ (خانه یک، @sec-ch42-h-mcda)؛ {M(h['a475'], '.3f')} $g$ ($475$ ساله، @sec-ch42-d-curve)",
         "اولی عددی از نقشه ساختگی برای مقایسه خانه‌هاست و دوره بازگشت ندارد؛ دومی از منحنی خطر آمده است", "تعریف"],
        ["۲", "میانه ظرفیت تقسیم بر سطح طراحی، برای بسامد خرابی $10^{-5}$ در سال", f"{M(c1, '.2f')} (@sec-ch41-d-seismic)؛ {M(c2, '.2f')} (@sec-ch41-d-closed)",
         "منحنی خطر. فقط آن را عوض کردیم و هر دو عدد به دست آمد", "پایه"],
        ["۳", "زمین پردیس", f"{M(x['site'] / 1e4, '.2f')} هکتار (@sec-ch43-h1-space)؛ {M(x['grid'] / 1e4, '.2f')} هکتار (جدول سه در سه با گام $60$ متر، @sec-ch43-e4-campus)",
         "اولی از ردپا و نسبت فرضی آمده و جای رشد هم در آن است؛ دومی فقط ۹ مربع $60$ متری است", "تعریف"],
        ["۴", "بهای قاعده منطقه‌بندی", f"{M(100 * d.zoning_price(0), '.1f')} درصد (@sec-ch43-e4-campus)؛ {M(100 * d.zoning_price(q), '.1f')} درصد (این کارگاه، $q=10$)",
         f"اولی فقط هزینه سفر را می‌شمارد. دومی با ترتیب مسیرها از {M(100 * min(op), '.1f')} تا {M(100 * max(op), '.1f')} درصد عوض می‌شود", "تعریف"],
        ["۵", "درصد دفعه‌هایی که خانه یک با وزن‌های تصادفی اول شد", f"از {M(100 * s[0], '.0f')} تا {M(100 * s[-1], '.0f')} درصد؛ {M(100 * s[1], '.0f')} درصد در @sec-ch42-h-mcda",
         "پهنای پراکندگی وزن‌ها", "پایه"],
        ["۶", "امتیاز تقاطع $Z_5$", f"{M(Nz[z5], '.0f')} با قاعده مسیر @sec-ch43-f4-weighted؛ {M(d.best_streets()['zoned'][z5], '.0f')} با بهترین مسیرها",
         "روش انتخاب مسیر. دومی کمترین مقدار است", "تعریف"],
        ["۷", "تراز سیل ده‌هزارساله", f"{M(h['z1e4'], '.2f')} متر؛ {M(h['truth'], '.2f')} متر (هر دو @sec-ch42-e-extrap)",
         "اولی با توزیع گامبل، دومی با قانون رودخانه ساختگی", "پایه"],
        ["۸", "عددهای سیل برحسب متر", f"{M(F[a, 1], '.2f')} (خانه یک، ارتفاع بالای تراز سیل)؛ {M(h['z100'], '.2f')} و {M(h['z1e4'], '.2f')} (تراز صدساله و ده‌هزارساله)",
         "دوره بازگشت تراز نقشه گفته نشده است. این عددها را نمی‌شود از هم کم کرد", "باز"],
    ]
    return d.table(["", "کمیت", "عددها و جایشان", "علت، و آزمون ما", "گونه"], rows,
                   "عددهایی که با هم نمی‌خوانند. " + END, "tbl-ch44-ds7-ledger", SRC,
                   [":-:", ":----", ":-------", ":-------", ":--:"], [5, 20, 33, 32, 10])


def cdr() -> str:
    h, x, t, g = d.handed(), d.land(), d.route(), d.growth()
    v = lambda y: M(f"{y:,.0f}".replace(",", chr(92) + ","))  # noqa: E731
    rows = [
        ["کدام خانه؟", "دو نامزد و شرط ترجیح", "خانه یک جلوتر است، تا وقتی وزن سیل از $0.23$ بیشتر باشد و بقیه ورودی‌ها عوض نشوند", "نقشه ساختگی؛ شتاب دو خانه با یک روش محاسبه شود"],
        ["ساختگاه چه عددی می‌دهد؟", "شتاب زمین با بسامد فراگذشت $10^{-4}$ در سال", f"{M(h['a1e4'], '.2f')} $g$", "یک منحنی خطر آموزشی"],
        ["ساختگاه چه عددی می‌دهد؟", "تراز سیل ده‌هزارساله", f"{M(h['z1e4'], '.1f')} تا {M(h['truth'], '.1f')} متر", "عدد اول با توزیع گامبل از سی سال داده؛ دومی قانون رودخانه ساختگی است"],
        ["ساختگاه چه عددی می‌دهد؟", "تندباد سه‌ثانیه‌ای، پنجاه‌ساله", f"{M(h['gust'], '.1f')} متر بر ثانیه", "شدت تلاطم فرضی"],
        ["چه فضایی؟", "ناخالص؛ ردپا؛ زمین", f"{v(d.val(43, 'space.gross_total'))}؛ {v(x['F'])}؛ {v(x['site'])} $\\mathrm{{m^2}}$", "نسبت $3.5$ فرض است و سهم رشد در آن جدا نوشته نشده است"],
        ["چه کنار چه؟", "رابطه‌ها، نه نقشه", "سه ردیف؛ تصویربرداری کنار اداری؛ فرآوری ترجیحاً در ردیف وسط", "جدول سفر آموزشی؛ منطقه‌بندی قاعده است، نه نتیجه"],
        ["بزرگ‌ترین قطعه؟", "پهنای لازم راهرو در پیچ، در این حساب", f"{M(t['yoke'], '.2f')} متر", f"جای آزاد $0.10$ متر؛ تا وقتی ضخامت درپوش از {M(t['t_turn'], '.1f')} متر کمتر است، نیم‌یوغ این پهنا را تعیین می‌کند"],
        ["رشد؟", "امید ریاضی هزینه سه راه (میلیون واحد پول): ماژولار؛ آماده؛ دیر", f"{M(g['modular'], '.2f')}؛ {M(g['provision'], '.2f')}؛ {M(g['retrofit'], '.2f')}", "زمین ماژول‌ها بی‌هزینه فرض شده است و ساختنشان بخش را تعطیل نمی‌کند"],
    ]
    return d.table(["پرسش", "کمیت", "مقدار", "شرط"], rows,
                   "عددهای اصلی فصل هفت گزارش طراحی مفهومی. همه در این کتاب با ورودی آموزشی حساب شده‌اند. " + END, "tbl-ch44-ds7-cdr", SRC,
                   [":----", ":------", ":------", ":-------"], [14, 24, 30, 32])


FRAGMENTS = dict(weights=weights, inputs=inputs, price=price, orders=orders, turn=turn, ledger=ledger, cdr=cdr)


def main():
    r = d.Report()
    r.line("break-even values (one input at a time)")
    r.table(["choice", "input", "today", "break-even", "change %"],
            [[a, b, x, y, "" if z is None else f"{100 * z:+.1f}"] for a, b, x, y, z in turns()], ["", "", ".4g", ".4g", ""])
    for k, fn in FRAGMENTS.items():
        t = fn()
        d.write_fragment(f"_44-gen-ds7-{k}.qmd", t)
        r.line(f"fragment {k}: {sum(1 for x in t.splitlines() if x.startswith('| '))} rows with the head")
    d.save("ds7_cdr", r)


if __name__ == "__main__":
    main()
