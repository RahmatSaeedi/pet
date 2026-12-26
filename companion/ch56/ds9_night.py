"""DS-IX tasks 1 and 2: the clocks of one night, who waits for whom, and the gap.

gap = (time until the next source can do the work) - (time the store lasts), zero if negative.
One load list, Chapter 52's evening; the pool, the tower and the full list are the other case."""
from __future__ import annotations

import functools

import ds9_lib as L
from ds9_lib import M, R

SRC = "companion/ch56/ds9_night.py"
TEACH = "نتیجه آموزشی — مقدار طراحی نیست."
WASTE = R("waste.liquid_streams")


def base() -> dict:
    """Every input of the links; times in h, in one flat dictionary so that a test can change one."""
    z = dict(L.AIR)
    z.update(cap=L.CAP, out=L.OUT_H, fan=L.EV["fan_tau_s"] / 3600, ready=(L.STEP["fan_exhaust"] + L.RUN_UP) / 3600,
             batt=R("elec.classes")["t_end_h"][0], charge=L.STEP["battery_side"] / 3600, fuel=R("elec.classes")["t_end_h"][2],
             tower_volume=1.0, tower_loss=1.0, room=WASTE["tank_volume_m3"] * 1000 - WASTE["inflow_L_per_week"],
             inflow=WASTE["inflow_L_per_week"] / 168)
    return z


_TOWER: dict = {}


def _tower(ratio: float, blow: bool = False) -> float:
    """Tower time for volume/loss = ratio (only this ratio counts), rounded to 0.01."""
    k = round(ratio, 2), blow
    if k not in _TOWER:
        _TOWER[k] = L.tower_h(volume=k[0], blow=blow)
    return _TOWER[k]


def links(z=None, blow: bool = False) -> dict:
    """name -> (time the store lasts, time until the next source can do the work), h."""
    z = z or base()
    return dict(fan=(z["fan"], z["ready"]), battery=(z["batt"], z["charge"]),
                air=(L.air_h(z), z["out"] + L.refill_min(z, z["out"], z["cap"]) / 60),
                tower=(_tower(z["tower_volume"] / z["tower_loss"], blow), z["out"]), fuel=(z["fuel"], z["out"]),
                waste=(z["room"] / z["inflow"], z["out"]))


def gaps(z=None, blow: bool = False) -> dict:
    return {k: max(b - a, 0.0) for k, (a, b) in links(z, blow).items()}


def longest(z=None, blow: bool = False) -> str:
    g = gaps(z, blow)
    k = max(g, key=g.get)
    return k if g[k] > 0 else "none"


def air_cases() -> list:
    """Seven readings of the same store: (name, lasts min, flow L/min, refill min, gap h)."""
    a, out = L.AIR, []
    for n, ch in (("listed", dict(leak=0)), ("listed+puzzle leak", dict(leak=L.puzzle_leak())), ("listed+bound", dict(leak=L.LEAK_BOUND)),
                  ("listed+assumed", {}), ("all+assumed", dict(share=1)),
                  ("start 6", dict(p1=L.SUP["p_low_gauge_bar"])), ("start 6, all", dict(p1=L.SUP["p_low_gauge_bar"], share=1))):
        z = dict(a, **ch)
        t, r = 60 * L.air_h(z), L.refill_min(z)
        out.append((n, t, L.air_flow(z), r, L.OUT_H + (r - t) / 60))
    return out


def loads() -> dict:
    """Demand (kW) of Chapter 52's full list per owner chapter, and the total."""
    own, by = R("ds9.owner_map"), {}
    lst = L.load(52, "common").all_loads()
    for x in lst:
        k = own.get(x["id"], 0)
        by[k] = by.get(k, 0.0) + x["P_kW"] * x["df"]
    return dict(by=by, total=sum(by.values()), part9=sum(v for k, v in by.items() if k))


def inputs_table() -> str:
    a, w, T = L.AIR, WASTE, L.STEP
    s = lambda x: rf"${x:g}\ \mathrm{{s}}$"  # noqa: E731
    F, W_ = "فرض، ", "فرض کارگاه"
    f = L.EV
    kw1 = L.NIGHT.BATT_AC + L.NIGHT.BATT_DC
    rows = [
        ["۱", "بادزن خروجی: زمان نصف شدن سرعت", s(f["fan_tau_s"]), F + "@sec-ch52-i-timeline"],
        ["۱", "وصل بادزن خروجی و ورودی به دیزل", rf"${T['fan_exhaust']:g}$ و {s(T['fan_supply'])}", F + "@tbl-ch52-steps"],
        ["۱", "دور گرفتن هر بادزن پس از وصل شدن", s(L.RUN_UP), F + "@sec-ch52-f-seq"],
        ["۱", "وصل یخچال؛ وصل بارهای باتری", rf"${T['lighting_fridge']:g}$؛ {s(T['battery_side'])}", F + "@tbl-ch52-steps"],
        ["۱", "بار باتری: رده ۱ فهرست عصر", rf"${kw1:.1f}\ \mathrm{{kW}}$", "@sec-ch52-i-timeline"],
        ["۱", "انرژی باتری", rf"${kw1 * R('elec.classes')['t_end_h'][0]:.0f}\ \mathrm{{kWh}}$", "از خواسته $2$ ساعت، @tbl-ch52-answers"],
        ["۱", "محتوای یخچال، مثل آب", rf"${f['fridge_mass_kg']:.0f}\ \mathrm{{kg}}$، از ${f['fridge_T_C'][0]:.0f}$ تا ${f['fridge_T_C'][1]:.0f}$ درجه", F + "@sec-ch52-i-timeline"],
        ["۱", "گرمایی که به یخچال می‌آید", rf"${f['fridge_leak_W']:.0f}\ \mathrm{{W}}$", F + "@sec-ch52-i-timeline"],
        ["۱", "سوخت ساعتی دیزل، فهرست عصر", rf"${L.EVENING_KW * L.SFC:.1f}\ \mathrm{{L/h}}$", "$532$ لیتر در $12$ ساعت، @sec-ch52-i-timeline"],
        ["۱", "سوخت برای $24$ ساعت، فهرست عصر", rf"${L.EVENING_KW * L.SFC * L.FUEL_H:.0f}\ \mathrm{{L}}$", "از خواسته $24$ ساعت؛ " + W_],
        ["۱", "مخزن و لوله هوای فشرده", rf"${a['V']:.1f}\ \mathrm{{m^3}}$", F + "@sec-ch56-c-receiver"],
        ["۱", "فشار نسبی آغاز", rf"${a['p1']:g}$ بار", F + "@sec-ch56-c-receiver"],
        ["۱", "فشار نسبی بسته شدن دریچه‌های هوا", rf"${a['p2']:g}$ بار", F + "@sec-ch56-c-receiver"],
        ["۱", "مصرف همه مصرف‌کننده‌ها، هوای آزاد", rf"${a['use']:.1f}\ \mathrm{{L/min}}$", "@sec-ch56-c-demand"],
        ["۱", "سهمی از این مصرف که پس از قطع برق ادامه دارد", rf"${a['share']:g}$", F + "@sec-ch56-c-receiver"],
        ["۱", "نشتی حلقه، هوای آزاد: سهم فرضی", rf"${a['leak']:.1f}\ \mathrm{{L/min}}$", F + "@sec-ch56-c-receiver"],
        ["۱", "نشتی حلقه، هوای آزاد: کران آزمون فصل", rf"${L.LEAK_BOUND}\ \mathrm{{L/min}}$", "@tbl-ch56-test"],
        ["۱", "جای خالی مخزن پسماند، آخر هفته", rf"${1000 * w['tank_volume_m3'] - w['inflow_L_per_week']:.0f}\ \mathrm{{L}}$", F + "@sec-ch55-e-tank"],
        ["۱", "ورودی مخزن پسماند", rf"${w['inflow_L_per_week']:.0f}\ \mathrm{{L}}$ در هفته", F + "@sec-ch55-e-tank"],
        ["۲", "مدت قطع برق شبکه", rf"${L.OUT_H:.0f}\ \mathrm{{h}}$", W_],
        ["۲", "ظرفیت کمپرسور، هوای آزاد", rf"${L.CAP:.1f}\ \mathrm{{L/min}}$", "@tbl-ch56-handover"],
        ["۳", "ثابت زمانی برگشت شبکه", rf"${R('psa.recovery_and_hra')['offsite_tau_h']:.0f}\ \mathrm{{h}}$", F + "@sec-ch52-h-rbd"],
        ["۳", "اختلاف فشار بسته شدن دو گروه دریچه", rf"${R('ds9.spring_step')['bar']:g}$ بار", W_],
        ["۴", "سطر «هوای فشرده و تصفیه آب»: توان نامی؛ تقاضا", rf"${plate('utility_plant'):.0f}$؛ ${loads_row('utility_plant'):.0f}\ \mathrm{{kW}}$", F + "داده‌های @sec-ch52"],
        ["۴", "دیزل فهرست عصر: بار نهایی؛ توان نامی", rf"$166$؛ ${L.NIGHT.P_G:.0f}\ \mathrm{{kW}}$", "@tbl-ch52-steps"],
        ["۱\\*", "آب مدار دوم", rf"${R('ch49.water_cycle')['system_volume_m3']:.0f}\ \mathrm{{m^3}}$", F + "@sec-ch49-u-time"],
        ["۱\\*", "تبخیر برای هر مگاوات‌ساعت گرما", rf"${L.val(49, 'water.evaporation_per_heat_rejected'):.0f}\ \mathrm{{kg}}$", "@tbl-ch49-handover"],
        ["۱\\*", "قطره‌بردگی با دبی کامل پمپ", rf"${L.val(49, 'water.drift_with_eliminator') * 3600:.1f}\ \mathrm{{kg/h}}$", "@tbl-ch49-handover"],
        ["۳\\*", "تخلیه برج، اگر باز بماند", rf"${L.blow_kg_h():.0f}\ \mathrm{{kg/h}}$", "@tbl-ch49-handover"],
        ["۱\\*", "گرمای واپاشی در $12$ ساعت اول پس از خاموش شدن رآکتور", rf"${L.decay_MWh(12):.3f}\ \mathrm{{MWh}}$", "برنامه فصل @sec-ch48"],
        ["۴\\*", "سوخت برای $24$ ساعت، رده‌های ۱ تا ۳ فهرست کامل", rf"${L.FULL_KW * L.SFC * 24:.0f}\ \mathrm{{L}}$", "@tbl-ch52-handover"],
    ]
    return L.table(["کار", "کمیت", "مقدار", "از کجا آمده است؟"], rows,
                   "داده‌های کارگاه. «فرض» یعنی فصل یا کارگاه آن را انتخاب کرده است؛ بقیه از همین فرض‌ها حساب شده‌اند. سطرهای ستاره‌دار فقط اگر رآکتور ساخته شود. هیچ عددی روی دستگاهی اندازه‌گیری نشده است. " + TEACH,
                   "tbl-ch56-ds9-inputs", SRC, [":---:", ":-------", ":------", ":-----"], [6, 45, 22, 27])


def power_table() -> str:
    """Electricity demand of the full list by owner chapter: printed before task 2 asks for it."""
    d = loads()
    b = d["by"]
    ks = (48, 49, 51, 53, 54, 55, 56)
    return L.table(["فصل"] + [str(k).translate(L.FA) for k in ks] + ["بقیه"],
                   [["تقاضا"] + [f"${b[k]:.1f}$" for k in ks] + [f"${b[0]:.1f}$"]],
                   "تقاضای برق در فهرست کامل فصل ۵۲ بر حسب کیلووات، به تفکیک فصل. این تقسیم در داده‌های آن فصل هست، نه در متنش. فصل ۵۰ سطر جدایی ندارد. " + TEACH,
                   "tbl-ch56-ds9-power", SRC, [":--"] + ["--:"] * 8, [16] + [10] * 7 + [14])


@functools.lru_cache(None)
def _all() -> tuple:
    return tuple(L.load(52, "common").all_loads())


def loads_row(i: str) -> float:
    return next(x["P_kW"] * x["df"] for x in _all() if x["id"] == i)


def plate(i: str) -> float:
    return next(x["P_kW"] for x in R("elec.loads") if x["id"] == i)


def matrix_table() -> tuple:
    """Interface table: what each system takes from another; number, '?' (no number) or '-'."""
    b = loads()["by"]
    kw = lambda c: rf"${b[c]:.1f}\ \mathrm{{kW}}$"  # noqa: E731
    dmp = L.CONS["damper_n"] * L.CONS["damper_V_L"] * L.CONS["damper_cycles_per_h"] / 60 * (L.SUP["p_gauge_bar"] * 1e5 + L.P0) / L.P0
    room = R("aux56.room")
    q, n, g = "؟", "—", "می‌دهد"
    rows = [
        ["استخر و مدار اول (@sec-ch48)", kw(48), r"$10\ \mathrm{MW}$ گرما", q, q, n],
        ["مدار دوم و برج (@sec-ch49)", kw(49), g, rf"${L.val(49, 'water.makeup_at_reference_cycles'):.2f}\ \mathrm{{kg/s}}$", n, n],
        ["شیمی آب (@sec-ch50)", q, n, q, n, n],
        ["تهویه (@sec-ch51)", kw(51), n, n, rf"${dmp:.1f}\ \mathrm{{L/min}}$", g],
        ["برق (@sec-ch52)", g, n, n, n, q],
        ["کنترل (@sec-ch53)", kw(53), n, n, n, q],
        ["آتش (@sec-ch54)", kw(54), n, rf"${L.val(54, 'water.demand_L_min'):.0f}\ \mathrm{{L/min}}$", q, n],
        ["پسماند (@sec-ch55)", kw(55), n, n, q, q],
        ["هوای فشرده، گاز، جرثقیل (همین فصل)", kw(56), n, n, g, rf"${room['V_m3'] * room['ach_per_h'] / 3600:.3f}\ \mathrm{{m^3/s}}$"],
    ]
    cells = [c for r in rows for c in r[1:] if c not in (n, g)]
    known = [c for c in cells if c != q]
    cap = (f"جدول واسط‌ها: هر سطر می‌گوید یک سامانه از سامانه‌های دیگر چه می‌گیرد. «می‌دهد» یعنی خود این سامانه آن را فراهم می‌کند. «؟» یعنی می‌گیرد، ولی فصل آن عددی نداده است. «—» یعنی این‌جا رابطه‌ای فرض نکرده‌ایم. عددها از یک لحظه نیستند: گرما و آب برج برای کار با ده مگاوات‌اند، آب آتش برای یک آتش، هوای فشرده میانگین یک روز کاری، و برق تقاضای کار عادی. "
           f"از ${len(cells)}$ واسط فقط ${len(known)}$ تا عدد دارند. " + TEACH)
    return L.table(["سامانه‌ای که می‌گیرد", "برق", "خنک‌کاری", "آب", "هوای فشرده", "تهویه"], rows, cap,
                   "tbl-ch56-ds9-matrix", SRC, [":-----", ":--:", ":--:", ":--:", ":--:", ":--:"], [28, 14, 14, 15, 14, 15]), len(cells), len(known), dmp


def main():
    rep = L.Report()
    rep.line("DS-IX tasks 1 and 2: clocks, links and gaps of one night (evening list of Chapter 52)")
    rep.kv("free air between start and closing pressure", L.air_store_L(), ".0f", "L")
    for n, t, q, r, g_ in air_cases():
        rep.line(f"  air, {n:18s} {q:7.2f} L/min  lasts {t:6.2f} min  refill {r:7.2f} min  gap {g_:6.2f} h")
    a = L.AIR
    for q in (L.puzzle_leak(), L.LEAK_BOUND, a["leak"]):
        z = dict(a, leak=q)
        rep.line(f"  leak {q:5.2f} L/min: loop in the morning {L.loop_gauge(q, 60 * (L.OUT_H - L.air_h(z))):.2f} bar(g); refill, leak only "
                 f"{L.refill_min(dict(z, use=1e-9), L.OUT_H):.0f} min; if the users go on after closing the loop is empty: {(a['p2'] * 1e5 / L.P0 * a['V'] * 1000) / (L.CAP - L.air_flow(z)):.0f} min")
    rep.kv("loop empty, assumed leak, after closing", next(t for t in range(3000) if L.loop_gauge(a["leak"], t) == 0) / 60, ".1f", "h")
    rep.kv("air, receiver without heat from the wall", L.air_adiabatic_min(), ".1f", "min")
    rep.kv("air, flows falling with absolute pressure", L.air_proportional_min(), ".1f", "min")
    rep.kv("evening list, demand", L.EVENING_KW, ".1f", "kW")
    rep.kv("evening list, fuel 24 h", L.EVENING_KW * L.SFC * 24, ".0f", "L")
    rep.kv("full list, classes 1 to 3, fuel 24 h", L.FULL_KW * L.SFC * 24, ".0f", "L")
    rep.kv("tower, 10 percent gone, blowdown open", L.tower_h(blow=True), ".2f", "h")
    rep.kv("tower, 10 percent gone, with pump heat (estimate)", L.tower_h(extra_MW=L.pump_heat_MW()), ".1f", "h")
    rep.kv("pump heat, upper estimate", 1000 * L.pump_heat_MW(), ".0f", "kW")
    rep.kv("Part IX demand that exists only with a reactor", sum(loads_row(i) for i in ("primary_pumps", "decay_pump", "secondary", "reactor_ic")), ".1f", "kW")
    ev, dr = L.tower_loss_kg(12)
    rep.kv("tower, first 12 h: evaporation, decay heat", ev, ".0f", "kg")
    rep.kv("tower, first 12 h: drift", dr, ".0f", "kg")
    rep.kv("tower, 10 percent gone, decay heat, one cycle", L.tower_h(), ".2f", "h")
    rep.kv("tower, 10 percent gone, decay heat, ten cycles", L.tower_h(cycles=10), ".2f", "h")
    rep.kv("tower, 10 percent gone, 10 MW", L.tower_h(10.0), ".3f", "h")
    rep.line()
    rep.line("link       lasts (h)   next source (h)   gap (h)")
    g = gaps()
    for k, (a, b) in links().items():
        rep.line(f"  {k:8s} {a:12.5f} {b:12.5f} {g[k]:12.5f}")
    rep.line(f"longest gap: {longest()}")
    d = loads()
    rep.line()
    for k in sorted(d["by"]):
        rep.line(f"  demand, owner chapter {k or 'other'}: {d['by'][k]:.2f} kW")
    rep.kv("Part IX", d["part9"], ".2f", "kW")
    rep.kv("whole list", d["total"], ".2f", "kW")
    t, n, k, dmp = matrix_table()
    rep.line(f"interfaces {n}, with a number {k}; dampers {dmp:.3f} L/min")
    L.save("ds9_night", rep)
    L.write_fragment("_56-gen-ds9-matrix.qmd", t)
    L.write_fragment("_56-gen-ds9-inputs.qmd", inputs_table())
    L.write_fragment("_56-gen-ds9-power.qmd", power_table())


if __name__ == "__main__":
    main()
