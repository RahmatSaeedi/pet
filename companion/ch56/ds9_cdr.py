"""DS-IX tables: the clocks, the night, the gaps, what turns the answer, the store turned round,
the discrepancies and the numbers of chapter 9 of the report."""
from __future__ import annotations

import ds9_lib as L
import ds9_night as N
import ds9_turn as T
from ds9_lib import M, R

SRC = "companion/ch56/ds9_cdr.py"
TEACH = N.TEACH
MIN, HR = r"\ \mathrm{min}$", r"\ \mathrm{h}$"


def tm(h: float) -> str:
    """A time in the unit a reader would use."""
    if h < 1 / 40:
        return rf"${3600 * h:.0f}\ \mathrm{{s}}$"
    if h < 1.99:
        return f"${60 * h:.1f}{MIN}" if h < 1 else f"${60 * h:.0f}{MIN}"
    if h < 100:
        return f"${h:.1f}{HR}" if abs(h - round(h)) > 0.02 else f"${h:.0f}{HR}"
    return f"${h / 24:.0f}$ روز"


def fuel_L_h() -> float:
    """Diesel of this night: the evening list."""
    return L.EVENING_KW * L.SFC


def cases() -> dict:
    return {c[0]: c for c in N.air_cases()}


def span(k: int, spec: str = ".0f") -> str:
    """Smallest to largest value of column k over the six rows of the air table."""
    v = [c[k] for c in N.air_cases() if c[0] != "listed+puzzle leak"]
    return f"${min(v):{spec}}$ تا ${max(v):{spec}}"


def listed_span(k: int, spec: str = ".0f") -> str:
    """The same for 0.55 of the use and a full receiver, leak from zero to the assumed share."""
    v = [c[k] for c in N.air_cases() if c[0].startswith("listed")]
    return f"${min(v):{spec}}$ تا ${max(v):{spec}}"


def sheets() -> str:
    a, z, f = L.AIR, N.base(), L.EV
    kw = L.NIGHT.BATT_AC + L.NIGHT.BATT_DC
    rows = [
        ["بادزن خروجی (@sec-ch51، @sec-ch52)", "چرخش پره‌ها", "—", tm(z["fan"]), "سرعت نصف و فشار بادزن یک‌چهارم مقدار آغازین می‌شود"],
        ["هوای فشرده (@sec-ch56-c-receiver)", rf"${L.air_store_L():.0f}\ \mathrm{{L}}$", listed_span(2, ".1f") + r"\ \mathrm{L/min}$", listed_span(1) + MIN, "دریچه‌های هوا بسته می‌شوند"],
        ["یخچال (@sec-ch52)", rf"${f['fridge_mass_kg'] * 4180 * 3 / 1000:.0f}\ \mathrm{{kJ}}$", rf"${f['fridge_leak_W']:.0f}\ \mathrm{{W}}$",
         rf"${f['fridge_mass_kg'] * 4180 * 3 / f['fridge_leak_W'] / 60:.0f}" + MIN, "محتوا از $5$ به $8$ درجه می‌رسد"],
        ["باتری (@sec-ch52)", rf"${kw * z['batt']:.0f}\ \mathrm{{kWh}}$", rf"${kw:.1f}\ \mathrm{{kW}}$", tm(z["batt"]), "بارهای رده ۱ بی‌برق می‌شوند"],
        ["سوخت دیزل، فهرست عصر (@sec-ch52)", rf"${24 * fuel_L_h():.0f}\ \mathrm{{L}}$", rf"${fuel_L_h():.1f}\ \mathrm{{L/h}}$", tm(z["fuel"]), "بارهای رده ۲ و ۳ بی‌برق می‌شوند"],
        ["آب مدار دوم، اگر رآکتور ساخته شود (@sec-ch49)", rf"${0.1 * R('ch49.water_cycle')['system_volume_m3']:.0f}\ \mathrm{{m^3}}$", rf"${sum(L.tower_loss_kg(12)) / 12:.0f}\ \mathrm{{kg/h}}$، میانگین $12$ ساعت", "حدود $24$ ساعت", "یک‌دهم آب مدار رفته است"],
        ["مخزن پسماند (@sec-ch55-e-tank)", rf"${z['room']:.0f}\ \mathrm{{L}}$ جای خالی", rf"${168 * z['inflow']:.0f}\ \mathrm{{L}}$ در هفته", tm(z["room"] / z["inflow"]), "جایی برای آب تازه نیست"],
    ]
    return L.table(["ذخیره", "اندازه", "دبی یا توان", "زمان دوام", "در پایان آن"], rows,
                   "برگه ۱: ذخیره بخش بر جریان. سطر بادزن نسبت دو عدد نیست: زمان مشخصه منحنی @eq-ch52-coast است. باتری و سوخت هم زمان تازه‌ای نمی‌دهند: اندازه‌شان را از خواسته $2$ و $24$ ساعت حساب کرده‌ایم و تقسیم همان را پس می‌دهد. زمان سوخت از راه افتادن دیزل شمرده می‌شود و بقیه از قطع برق. " + TEACH,
                   "tbl-ch56-ds9-sheets", SRC, [":-----", ":---", ":---", ":---", ":-----"], [26, 16, 20, 14, 24])


def air_table() -> str:
    a = L.AIR
    d, q, b = "ندارد", rf"فرضی، ${a['leak']:.1f}$", rf"کران آزمون، ${L.LEAK_BOUND}$"
    head = {"listed": ("$0.55$", d, "$7$"), "listed+bound": ("$0.55$", b, "$7$"), "listed+assumed": ("$0.55$", q, "$7$"),
            "all+assumed": ("همه", q, "$7$"), "start 6": ("$0.55$", q, "$6$"), "start 6, all": ("همه", q, "$6$")}
    rows = [[*head[n], f"${f:.1f}$", f"${t:.1f}$", f"${r:.0f}$", f"${g:.1f}$"] for n, t, f, r, g in N.air_cases() if n in head]
    return L.table(["مصرف", "نشتی ($\\mathrm{L/min}$)", "فشار نسبی آغاز (بار)", "جریان ($\\mathrm{L/min}$)", "زمان دوام ($\\mathrm{min}$)", "پر شدن دوباره ($\\mathrm{min}$)", "کسری ($\\mathrm{h}$)"], rows,
                   "هوای فشرده در شش حالت؛ جریان‌ها هوای آزادند. دو ستون آخر را در برگه ۲ می‌سازیم. پر شدن دوباره از برگشت شبکه تا فشار نسبی $4.5$ بار شمرده شده است. " + TEACH,
                   "tbl-ch56-ds9-air", SRC, [":----", ":---", "--:", "--:", "--:", "--:", "--:"], [13, 21, 14, 14, 13, 14, 11])


def gap_table() -> str:
    k, g = N.links(), N.gaps()
    T_, f = L.STEP, L.EV
    fridge = f["fridge_mass_kg"] * 4180 * 3 / f["fridge_leak_W"] / 3600
    rows = [
        ["تهویه", "چرخش بادزن خروجی", "دیزل", tm(k["fan"][0]), rf"{tm(k['fan'][1])}، با سرعت کامل", tm(g["fan"])],
        ["تهویه", "هوای فشرده", "کمپرسور، با شبکه", listed_span(1) + MIN, r"$12\ \mathrm{h}$ و " + listed_span(3) + MIN, listed_span(4, ".1f") + HR],
        ["داروهای یخچال", "گرمای ویژه محتوا", "دیزل، پله سوم", rf"${60 * fridge:.0f}{MIN}", tm(T_["lighting_fridge"] / 3600), "$0$"],
        ["کنترل، پایش و رایانه", "باتری", "دیزل، پله چهارم", tm(k["battery"][0]), tm(k["battery"][1]), "$0$"],
        ["همه بارهای دیزل", "سوخت", "شبکه", tm(k["fuel"][0]), tm(k["fuel"][1]), "$0$"],
        ["خنک‌کاری مدار دوم، اگر رآکتور ساخته شود", "آب مدار، با تخلیه برج بسته", "آب جبرانی، با شبکه", "حدود $24$ ساعت", tm(k["tower"][1]), "$0$"],
        ["زهکش آزمایشگاه", "جای خالی مخزن", "تخلیه مخزن، اگر تا برگشت شبکه عقب بیفتد", tm(k["waste"][0]), tm(k["waste"][1]), "$0$"]]
    return L.table(["چه سامانه‌ای منتظر است؟", "تا رسیدن منبع بعدی، کدام ذخیره؟", "منبع بعدی", "زمان دوام", "منبع بعدی از کی کار را انجام می‌دهد؟", "کسری زمان"], rows,
                   "برگه ۲: کسری زمان. زمان‌ها از لحظه قطع برق‌اند و شبکه پس از $12$ ساعت برمی‌گردد. سطر هوا برای $0.55$ مصرف و آغاز با فشار نسبی $7$ بار است، از بی‌نشتی تا نشتی فرضی؛ زمان دوام کوتاه‌تر با پر شدن طولانی‌تر همراه است. صفر یعنی در این حساب کسری نیست، نه اینکه ذخیره کافی است. " + TEACH,
                   "tbl-ch56-ds9-loss", SRC, [":-----", ":-----", ":----", ":--", ":--", ":--"], [20, 20, 17, 13, 17, 13])


def night_table() -> str:
    s = L.STEP
    late = max(c[3] for c in N.air_cases()) / 60
    rows = [
        ["$0$", "شبکه می‌رود. باتری برق بارهای رده ۱ را می‌دهد. کمپرسور و پمپ آب جبرانی می‌ایستند", "@sec-ch52، @sec-ch56", "رده بار"],
        [tm(L.EV["fan_tau_s"] / 3600), "سرعت بادزن‌ها نصف شده است؛ فشار سلول $-1.5$ پاسکال نسبت به بیرون", "@sec-ch51-g-trip", "لختی چرخ بادزن"],
        [tm(s["fan_exhaust"] / 3600), "بادزن خروجی از دیزل برق می‌گیرد و تا ثانیه $13$ دور می‌گیرد", "@sec-ch52-f-seq", "راه افتادن دیزل"],
        [tm(s["fan_supply"] / 3600), "بادزن ورودی هم برق می‌گیرد", "@sec-ch52-f-seq", "پله‌های دیزل"],
        [tm(s["battery_side"] / 3600), "بارهای باتری روی دیزل می‌آیند", "@sec-ch52-f-seq", "پله‌های دیزل"],
        [span(1) + MIN, "فشار نسبی هوا به $4.5$ بار می‌رسد. دریچه‌های هوای آزمایشگاه داغ بسته می‌شوند", "@sec-ch56-c-receiver", "مصرف، نشتی و فشار آغاز"],
        [r"$2\ \mathrm{h}$", "فقط اگر دیزل راه نیفتاده باشد: باتری خالی می‌شود", "@sec-ch52-i-timeline", "بار باتری"],
        [rf"${L.OUT_H:.0f}{HR}", "شبکه برمی‌گردد و کمپرسور راه می‌افتد", "—", "فرض کارگاه"],
        [rf"از برگشت شبکه تا حدود ${late:.1f}$ ساعت پس از آن", "فشار نسبی حلقه دوباره به $4.5$ بار می‌رسد", "@sec-ch56-c-receiver", "نشتی و مصرف"],
        ["حدود $24$ ساعت", "اگر شبکه برنگشته باشد: سوخت حساب‌شده تمام می‌شود. اگر رآکتور ساخته شود، یک‌دهم آب مدار دوم هم رفته است", "@sec-ch52، @sec-ch49", "بار دیزل؛ گرما و قطره‌بردگی"],
        ["$7$ روز", "مخزن پسماند پر می‌شود، اگر تا آن وقت تخلیه نشود", "@sec-ch55-e-tank", "جای خالی در لحظه قطع برق"],
        ["$23.6$ روز یا بیشتر", "اگر رآکتور ساخته شود و هیچ گرمایی از استخر بیرون نرود: آب به $100$ درجه می‌رسد", "@tbl-ch48-threeclocks", "سوخت درون قلب و قفسه"],
    ]
    return L.table(["زمان پس از قطع برق", "چه رخ می‌دهد؟", "فصل مالک", "وابسته به"], rows,
                   "برگه ۲: خط زمان یک شب، محاسبه‌ای با عددهای آموزشی. نه پیش‌بینی است و نه دستور کار در قطع برق. بازه هوای فشرده شش حالت @tbl-ch56-ds9-air را دارد. " + TEACH,
                   "tbl-ch56-ds9-night", SRC, [":---", ":--------", ":----", ":----"], [17, 45, 20, 18])


LEAKS = lambda: (0.0, L.puzzle_leak(), float(L.LEAK_BOUND), None)  # noqa: E731


def share_span(f: float, blow: bool) -> str:
    """Share of the draws in which the air has the longest gap, smallest to largest over the four leaks."""
    v = [100 * T.together(f, q, blow)["first"].get("air", 0) for q in LEAKS()]
    fmt = lambda x: "$100$" if x > 99.999 else "بیش از $99.9$" if x > 99.9 else f"${x:.0f}$"  # noqa: E731
    a, b = fmt(min(v)), fmt(max(v))
    return (a if a == b or a.startswith("بیش") else f"{a} تا {b}") + " درصد"


def turn_table() -> str:
    c, o = R("ds9.changes")["fractions"], T.one_at_a_time()
    rows = []
    for f in c:
        q = T.together(f)
        one = sum(v == "air" for (k, x), v in o.items() if abs(abs(x) - f) < 1e-9)
        n = sum(1 for (k, x) in o if abs(abs(x) - f) < 1e-9)
        rows.append([rf"${100 * f:.0f}$ درصد", f"${one}$ از ${n}$", share_span(f, False), share_span(f, True),
                     f"${100 * q['below']:.0f}$ درصد" if q["below"] >= 0.005 or not q["below"] else "کمتر از یک درصد"])
    return L.table(["اندازه تغییر", "یکی‌یکی", "همه با هم، تخلیه برج بسته", "همه با هم، تخلیه برج باز", "دریچه‌ها پیش از قطع برق هم بسته بوده‌اند"], rows,
                   f"در چند حالت بزرگ‌ترین کسری مال هوای فشرده است؟ ${len(N.base())}$ ورودی: حجم، دو فشار، مصرف، سهم آن، نشتی و ظرفیت کمپرسور؛ مدت قطع برق؛ دو ورودی برای هر یک از بادزن، باتری، آب مدار و پسماند؛ زمان سوخت. در ستون دوم هر مرتبه فقط یکی از آن‌ها به همین اندازه کمتر یا بیشتر شده است، به درصد مقدار خودش. ستون‌های بعد سهمی از ${R('ds9.changes')['draws']}$ مجموعه تصادفی‌اند که در آن‌ها همه ورودی‌ها هم‌زمان، حداکثر تا همین اندازه، عوض شده‌اند؛ بازه از چهار مقدار میانی نشتی است: $0$، $1.5$، ${L.LEAK_BOUND}$ و ${L.AIR['leak']:.0f}$ لیتر در دقیقه. در حالت‌های ستون آخر فشار آغاز از فشار بسته شدن کمتر است، پس حالت این شب نیستند. اگر آن‌ها را کنار بگذاریم، ستون سوم همان می‌شود. " + TEACH,
                   "tbl-ch56-ds9-turn", SRC, [":---", ":--", ":--", ":--", ":--"], [14, 15, 24, 24, 23])


def sizes() -> dict:
    a, t = L.AIR, L.OUT_H
    dry = dict(a, leak=0)
    return dict(air=a["V"] * t / L.air_h(), air_x=t / L.air_h(), air_dry=a["V"] * t / L.air_h(dry), air_x_dry=t / L.air_h(dry), fuel=fuel_L_h() * t,
                air_window=a["V"] * t / L.air_h() * (a["p1"] - a["p2"]) / (a["p1"] - a["p2"] + 1),
                add_L=N.loads_row("utility_plant") * L.SFC * t, full_L=L.FULL_KW * L.SFC * t, tower=sum(L.tower_loss_kg(t)) / 1000, waste=t * N.base()["inflow"])


def size_table() -> str:
    s = sizes()
    rows = [["هوای فشرده", listed_span(2, ".1f") + r"\ \mathrm{L/min}$", rf"مخزن و لوله ${s['air_dry']:.0f}$ تا ${s['air']:.0f}\ \mathrm{{m^3}}$", rf"${L.AIR['V']:.1f}\ \mathrm{{m^3}}$", rf"${s['air_x_dry']:.0f}$ تا ${s['air_x']:.0f}$ برابر"],
            ["سوخت، فهرست عصر", rf"${fuel_L_h():.1f}\ \mathrm{{L/h}}$", rf"${s['fuel']:.0f}\ \mathrm{{L}}$", rf"${24 * fuel_L_h():.0f}\ \mathrm{{L}}$", f"${s['fuel'] / (24 * fuel_L_h()):.1f}$ برابر"],
            ["آب مدار دوم، اگر رآکتور ساخته شود", rf"${1000 * s['tower'] / 12:.0f}\ \mathrm{{kg/h}}$", rf"${s['tower']:.1f}\ \mathrm{{m^3}}$", r"$10\ \mathrm{m^3}$، یک‌دهم مدار", f"${s['tower'] / 10:.1f}$ برابر"],
            ["جای خالی پسماند", rf"${N.base()['inflow']:.1f}\ \mathrm{{L/h}}$", rf"${s['waste']:.0f}\ \mathrm{{L}}$", rf"${N.base()['room']:.0f}\ \mathrm{{L}}$", f"${s['waste'] / N.base()['room']:.2f}$ برابر"]]
    return L.table(["ذخیره", "جریان", "اندازه برای $12$ ساعت", "آنچه در حساب داریم", "نسبت لازم به موجود"], rows,
                   "برگه ۴: همان رابطه، وارونه: ذخیره برابر جریان ضرب در زمان. هیچ‌کدام پیشنهاد اندازه نیست، و نسبت کمتر از یک به معنای کافی بودن ذخیره نیست. " + TEACH,
                   "tbl-ch56-ds9-size", SRC, [":----", ":---", ":----", ":----", ":---"], [21, 20, 22, 20, 17])


def ledger() -> str:
    a, s = L.AIR, sizes()
    t1, t2 = 60 * L.air_h(dict(a, leak=0)), 60 * L.air_h()
    r1, r2 = L.val(47, "firewater.retention_design_m3"), L.val(54, "water.retention_design_own_demand_m3")
    fan = L.val(49, "tower.fan_power_design") / 1000
    sec = N.loads_row("secondary")
    rows = [
        ["زمان دوام هوای فشرده", f"${t1:.0f}$ و ${t2:.0f}{MIN} (@sec-ch56-c-receiver)", f"${t1 / t2:.1f}$ برابر", f"فقط نشتی: هیچ، یا سهم فرضی ${a['leak']:.0f}$ لیتر در دقیقه", "پایه", "اندازه‌گیری نشتی"],
        ["سوخت دیزل برای $12$ ساعت", rf"${s['fuel']:.0f}\ \mathrm{{L}}$ (@sec-ch52-i-timeline)؛ ${s['full_L']:.0f}\ \mathrm{{L}}$ از فهرست کامل (@sec-ch52-u-full)", f"${s['full_L'] / s['fuel']:.1f}$ برابر", rf"فقط فهرست بار: ${L.EVENING_KW:.0f}$ یا ${L.FULL_KW:.0f}$ کیلووات", "پایه", "نام فهرست کنار عدد"],
        ["زمان رفتن یک‌دهم آب مدار دوم", rf"$0.7{HR} (@tbl-ch49-stopped)؛ حدود $24{HR} (برگه ۱)", "بیش از سی برابر", "فقط گرما: $10$ مگاوات، یا گرمای واپاشی", "پایه", "نوشتن توان کنار زمان"],
        ["زمان رسیدن فشار سلول به فشار بیرون", r"$3.6\ \mathrm{s}$؛ هیچ‌وقت (@sec-ch51-g-trip)", "—", "دو رویداد: فقط بادزن‌های خروجی می‌ایستند، یا هر سه بادزن", "تعریف", "نام رویداد کنار عدد"],
        ["توان برق مدار دوم", rf"${sec:.0f}\ \mathrm{{kW}}$ (فهرست کامل فصل @sec-ch52)؛ ${fan:.1f}\ \mathrm{{kW}}$ روی محور (@sec-ch49)", "دو پایه: برق ورودی و توان محور", "عدد دوم فقط بادزن است. توان پمپ را هیچ فصل این بخش نداده است", "باز", "توان پمپ مدار دوم"],
        ["حجم حبس آب آتش‌نشانی", rf"${r1:.0f}$ (@sec-ch47-j-fire)؛ ${r2:.0f}\ \mathrm{{m^3}}$ (@sec-ch54-g-water)", f"${r1 / r2:.2f}$ برابر", "فقط دبی: $3000$ یا $1202$ لیتر در دقیقه", "پایه", "دبی‌ای که آتش‌نشانی می‌گوید"],
        ["زمان دوام باتری و سوخت", "$2$ و $24$ ساعت، در فصل @sec-ch52 و برگه ۱", "هیچ", "ذخیره را از همین زمان‌ها حساب کرده‌اند. هم‌خوانی چیزی را وارسی نمی‌کند", "—", "—"]]
    rows = [[i] + r for i, r in zip("۱۲۳۴۵۶۷", rows)]
    return L.table(["", "کمیت", "عددها و جایشان", "اختلاف", "علت", "گونه", "چه چیزی روشنش می‌کند؟"], rows,
                   "کمیت‌هایی از بخش نهم و فصل ۴۷ که با یک نام دو مقدار دارند، و در سطر آخر یک هم‌خوانی که وارسی نیست. " + TEACH,
                   "tbl-ch56-ds9-ledger", SRC, [":-:", ":----", ":------", ":---", ":------", ":--:", ":-----"], [3, 16, 24, 11, 23, 8, 15])


def cdr() -> str:
    g, s = N.gaps(), sizes()
    p = T.rooms()
    r = [["کدام ذخیره؟", "زمان دوام هوای فشرده", span(1) + MIN, "شش حالت @tbl-ch56-ds9-air: مصرف، نشتی، فشار آغاز"],
         ["کدام سامانه منتظر است؟", "کسری زمان تهویه، به علت هوا", span(4) + HR + "، با پر شدن دوباره حلقه", "شبکه پس از $12$ ساعت؛ کمپرسور در رده ۴؛ دریچه با فنر بسته می‌شود"],
         ["کدام سامانه منتظر است؟", "کسری زمان تهویه، به علت برق", tm(g["fan"]), "پایان ذخیره: نصف سرعت؛ دیزل در ثانیه $10$ و $3$ ثانیه دور گرفتن"],
         ["کدام سامانه منتظر است؟", "کسری زمان یخچال، باتری، سوخت، آب مدار دوم، مخزن پسماند", "$0$", "شبکه پس از $12$ ساعت؛ دیزل در کار؛ تخلیه برج بسته"],
         ["اتاق‌ها؟", "فشار سلول، هر دو خروجی بسته", rf"${p['exhaust'][2]:+.1f}\ \mathrm{{Pa}}$ نسبت به بیرون", "بادزن ورودی کار می‌کند؛ شبکه سه اتاق فصل @sec-ch51"],
         ["اتاق‌ها؟", "فشار سلول، فقط دریچه ورودی بسته", rf"${p['supply'][2]:+.1f}\ \mathrm{{Pa}}$ نسبت به بیرون", "بادزن‌های خروجی کار می‌کنند؛ همان شبکه"],
         ["واسط‌ها؟", "واسط‌های عدددار", "$%d$ از $%d$" % N.matrix_table()[1:3][::-1], "رابطه‌ها را خودمان نوشته‌ایم"],
         ["اندازه؟", "حجم مخزن و لوله که $12$ ساعت دوام می‌آورد", rf"${s['air_dry']:.0f}$ تا ${s['air']:.0f}\ \mathrm{{m^3}}$", "$0.55$ مصرف، بی‌نشتی تا نشتی فرضی؛ پیشنهاد اندازه نیست"]]
    return L.table(["پرسش", "کمیت", "مقدار", "شرط"], r,
                   "عددهای اصلی فصل نه گزارش طراحی مفهومی. همه محاسبه‌شده در این کتاب با ورودی آموزشی‌اند. " + TEACH,
                   "tbl-ch56-ds9-cdr", SRC, [":----", ":-------", ":-----", ":------"], [17, 31, 23, 29])


def main():
    rep = L.Report()
    s = sizes()
    rep.line("DS-IX tables: the store turned round, 12 h")
    for k, v in s.items():
        rep.kv(k, v, ".4g")
    L.save("ds9_cdr", rep)
    for n, f in (("sheets", sheets), ("air", air_table), ("loss", gap_table), ("night", night_table), ("turn", turn_table), ("size", size_table), ("ledger", ledger), ("cdr", cdr)):
        L.write_fragment(f"_56-gen-ds9-{n}.qmd", f())


if __name__ == "__main__":
    main()
