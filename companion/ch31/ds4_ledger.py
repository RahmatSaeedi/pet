"""DS-IV task 8: which numbers of Part IV do not agree, and why; then the
data table and the summary table of the report (ds4_inputs, ds4_cdr).

Every number is taken from the task programs, which read the owner chapters
by name. A row holds two values of one quantity, the difference WITH its
percentage base, the cause and the kind of cause:
  basis (one quantity, other inputs), definition (one name, two quantities),
  data (two published numbers), model (two ways of calculating), open (cause
  not found). `tested` is True where the cause was changed ALONE and the
  difference went away; every other cause is the one the owner chapter names.

Writes expected/ds4_ledger.txt, chapters/31/_31-gen-ds4-ledger.qmd (table
tbl-ch31-ds4-ledger) and the data of two studio figures,
diagrams/data/ch31-ds4-spread.csv and ch31-ds4-tubes.csv.
"""
from __future__ import annotations

import csv
import math
import os

import common as c  # noqa: F401
from ds4_lib import NL, ROOT, Report, load, pct_of, read_kv, val, write_fragment
import ds4_basis as B
import ds4_prod as P

KIND = {"basis": "پایه", "definition": "تعریف", "data": "داده",
        "model": "مدل", "open": "باز", "none": "—"}


def m(x: float, spec: str) -> str:
    return f"${x:{spec}}$"


def pct(x: float) -> str:
    return f"${x:+.1f}$ درصد"


def sci(x: float, d: int = 2) -> str:
    a, b = f"{x:.{d}e}".split("e")
    return f"${a}\\times10^{{{int(b)}}}$"


def spectrum() -> dict:
    """phi_W/phi_th in the core: 1/E tail counted from the cadmium cut-off
    (Ch 18) against the integral of the Chapter 6 composite spectrum, whose
    tail joins at a few kT. `moved` is the Ch 18 relation with ONLY that lower
    edge moved: it gives the Ch 6 number, so the edge is the cause."""
    inp = load(6, "inputs")
    sharp = 2.0 * math.sqrt(inp.conv("E0_eV") / inp.conv("E_cd_eV"))
    f = inp.position("in-core")["f"]
    w = read_kv(6, "lesson_conventions", "phi_W = n v0 (whole spectrum, 1/v reading)")
    t = read_kv(6, "lesson_conventions", "phi_th (sub-cadmium part, Hogdahl)")
    edge = inp.reg("spectra06.joining_kT") * load(6, "model").kt(inp.reg("hrr.inlet_temperature") + 273.15)
    moved = 1.0 + 2.0 * math.sqrt(inp.conv("E0_eV") / edge) / f
    return dict(f=f, sharp=1.0 + sharp / f, integral=w / t, edge=edge, moved=moved)


# [start: rows]
def rows() -> list[dict]:
    s, ht, fi, v, sp = P.solve(), B.heating(), B.fission(), B.vial(), spectrum()
    bm, lu, cb, al, reb = s["bm"], s["lu"], s["cb"], s["al"], s["reb"]["Lu-177"]
    h = bm["hour"]
    best = [x["best"][0] for x in (al["step"], al["hot"], al["hot_w"])]

    def row(key, q, a, b, two, diff, why, kind, cure, tested=False, base=""):
        return dict(key=key, q=q, a=a, b=b, two=two, diff=diff, why=why,
                    kind=kind, cure=cure, tested=tested, base=base,
                    ratio=max(a, b) / min(a, b))
    d1, d2 = pct_of(h["Ch 28 no foil"], h["Ch 29"]), pct_of(bm["guide"], h["Ch 29"])
    d3 = pct_of(bm["cu28"], bm["cu29"])
    d4 = pct_of(cb["fpd_hot"], cb["fpd40"])
    d7, d10 = ht["drop"], pct_of(sp["integral"], sp["sharp"])
    d11 = pct_of(fi["rate_ch6"], fi["rate"])
    d12 = pct_of(v["m30"], v["m0"])
    on = "، بر پایه "
    return [
        row("f18", "$^{18}\\mathrm F$ پس از یک ساعت با $50$ میکروآمپر، "
            "[GBq]{.ltr}", h["Ch 29"], h["Ch 28 no foil"],
            f"{m(h['Ch 29'], '.1f')} (@sec-ch29)؛ "
            f"{m(h['Ch 28 no foil'], '.1f')} (@sec-ch28)",
            pct(d1) + on + "فصل @sec-ch29",
            "در عدد فصل @sec-ch29 باریکه از دو ورقه پنجره گذشته است و در عدد فصل "
            "@sec-ch28 از هیچ ورقه‌ای. با انرژی ورود یکسان، دو برنامه یک عدد می‌دهند", "basis", "write",
            True, "Ch 29"),
        row("guide", "همان کمیت", h["Ch 29"], bm["guide"],
            f"{m(h['Ch 29'], '.1f')} (@sec-ch29)؛ {m(bm['guide'], '.1f')} "
            "(راهنمای آژانس)", pct(d2) + on + "فصل @sec-ch29",
            "هدف آب با پروتون $18$ [MeV]{.ltr} به این عدد نمی‌رسد، حتی اگر همه "
            "اکسیژنش اکسیژن ۱۸ باشد (@sec-ch28-g-yield). راهنما ترکیب هدف خود را "
            "نمی‌گوید", "open", "measure",
            base="Ch 29"),
        row("cu64", "$^{64}\\mathrm{Cu}$ پس از دو ساعت با $20$ میکروآمپر، "
            "[GBq]{.ltr}", bm["cu29"], bm["cu28"],
            f"{m(bm['cu29'], '.2f')} (@sec-ch29)؛ {m(bm['cu28'], '.2f')} "
            "(@sec-ch28)", pct(d3) + on + "فصل @sec-ch29",
            "دو پنجره انرژی پرتو: $10.9$ تا $6.9$ و $12$ تا $9$. با پنجره یکسان، "
            "دو برنامه یک عدد می‌دهند. گالیم ۶۸ و زیرکونیم ۸۹ هم در دو فصل دو "
            "پنجره انرژی و دو عدد دارند", "basis", "write", True, "Ch 29"),
        row("cycle", "طول چرخه، روز", cb["fpd40"], cb["fpd_hot"],
            f"{m(cb['fpd40'], '.2f')} (@sec-ch26، @sec-ch31)؛ "
            f"{m(cb['fpd_hot'], '.2f')} (@sec-ch18)",
            pct(d4) + on + "عدد اول", "اولی زمان لازم برای پنج درصد سوختگی در محک "
            "است؛ دومی زمانی است که قلب گرم با واکنش‌پذیری اضافی خود کار می‌کند", "basis", "write",
            base="step"),
        row("share", "سهم $^{177}\\mathrm{Lu}$ از تله شار، درصد",
            100 * lu["share"], 100 * lu["siteday"],
            f"{m(100 * lu['share'], '.2f')} (فعالیت)؛ "
            f"{m(100 * lu['siteday'], '.1f')} (روز-جایگاه)",
            f"{m(lu['ratio'], '.0f')} برابر", "اولی فعالیت لازم را بر ظرفیت "
            "تقسیم می‌کند؛ دومی روزهایی را می‌شمارد که یک جایگاه پر است، اگر در هر "
            "هفته کار رآکتور یک کپسول تازه هفت روز تابش ببیند", "definition", "write"),
        row("need", "نیاز $^{177}\\mathrm{Lu}$ در هر چرخه $40.14$ روزه، [GBq]{.ltr}",
            reb["dem40"], reb["wdem"], f"{m(reb['dem40'], '.0f')} "
            f"(@sec-ch26، با دوزهای @sec-ch05)؛ {m(reb['wdem'], '.0f')} (تمرین "
            "@sec-ch25)",
            f"{m(reb['wdem'] / reb['dem40'], '.0f')} برابر", "دومی ورودی ساختگی "
            "مسئله برنامه‌ریزی هفتگی است، نه نیاز بیمار", "definition", "write"),
        row("heat", "گرمایش اکسید لوتسیم، [W/g]{.ltr}", ht["lu"][3], ht["new"],
            f"{m(ht['lu'][3], '.1f')} (@sec-ch23)؛ {m(ht['new'], '.1f')} "
            "(این کارگاه)", pct(d7) + on + "فصل @sec-ch23",
            "غنای $80$ درصد در اولی و $60$ درصد در دومی، و کاهش متفاوت آهنگ "
            f"گیراندازی در دو کپسول (ضریب {m(ht['ss23'], '.3f')} در برابر {m(lu['fac'], '.3f')})", "basis",
            "calculate", base="Ch 23"),
        row("row", "شار ردیف گرافیت، نسبت به عدد فصل @sec-ch31",
            al["spread"]["pitch 4"]["ratio"], al["spread"]["pitch 5"]["ratio"],
            f"{m(al['spread']['pitch 4']['ratio'], '.2f')}؛ "
            f"{m(al['spread']['pitch 5']['ratio'], '.2f')} (@sec-ch10)",
            f"{m(al['max_over_min'], '.1f')} برابر", "دو فاصله از مرکز قلب، چهار "
            "و پنج گام شبکه؛ «ردیف گرافیت» یک نام است برای جاهایی با شارهای "
            "متفاوت", "definition", "calculate"),
        row("tubes", "بهترین تعداد لوله باریکه", 1.0, 2.0,
            f"${best[0]}$ (چرخه $40.14$ روزه)؛ ${best[1]}$ (چرخه گرم)؛ ${best[2]}$ "
            "(چرخه گرم، ارزش روزانه)", "تصمیم عوض می‌شود",
            "طول چرخه، و این که ارزش لوله برای هر چرخه ثابت است یا برای هر روز",
            "basis", "decide", True),
        row("spectrum", "نسبت شار وستکات به شار حرارتی، "
            "$\\phi_\\mathrm W/\\phi_\\mathrm{th}$، درون قلب",
            sp["sharp"], sp["integral"], f"{m(sp['sharp'], '.3f')} (@sec-ch18-k-cdwestcott)؛ "
            f"{m(sp['integral'], '.3f')} (@sec-ch06)",
            pct(d10) + on + "فصل @sec-ch18", "اولی دنباله اپی‌ترمال را از $0.5$ "
            "الکترون‌ولت (قطع کادمیم) می‌شمارد و دومی از حدود $0.13$. با جابه‌جا "
            "کردن همین مرز، یکی به دیگری می‌رسد", "definition", "write", True,
            "Ch 18"),
        row("fission", "شکافت در ثانیه در هر مگاوات", fi["rate"],
            fi["rate_ch6"], f"{sci(fi['rate'], 1)} (@sec-ch27)؛ "
            f"{sci(fi['rate_ch6'], 3)} (@sec-ch06)",
            pct(d11) + on + "فصل @sec-ch27", "یکی $201$ مگاالکترون‌ولت برای هر "
            "شکافت می‌گیرد و دیگری $194$. گرمای فوتون‌های گیراندازی در $194$ نیست و "
            "بخشی از اختلاف را به آن نسبت می‌دهند؛ محک منشأ عدد خود را نگفته است", "data", "write",
            base="Ch 27"),
        row("isomer", "نسبت $^{177\\mathrm m}\\mathrm{Lu}$ به "
            "$^{177}\\mathrm{Lu}$ در پایان تابش", v["m0"], v["m30"],
            f"{sci(v['m0'], 3)} (@sec-ch25)؛ {sci(v['m30'], 1)} (@sec-ch30)",
            "تقریباً هیچ", "توافق هست، ولی وارسی نیست: هر دو از یک نسبت فرضی "
            "شروع کرده‌اند", "none", "none", base="Ch 25"),
    ]
# [end: rows]


def main():
    rs = rows()
    r = Report()
    r.line("DS-IV task 8: numbers of Part IV that do not agree")
    for x in rs:
        r.kv(f"{x['key']}: first", x["a"], ".5g")
        r.kv("  second", x["b"], ".5g")
        r.kv("  larger over smaller", x["ratio"], ".4f")
        r.line(f"  kind {x['kind']}, cure {x['cure']}, cause tested alone: "
               f"{'yes' if x['tested'] else 'no'}")
    sp = spectrum()
    r.kv("phi_W/phi_th, Ch 18 relation, tail from 0.5 eV", sp["sharp"], ".4f")
    r.kv("  the same, tail from the Ch 6 edge", sp["moved"], ".4f")
    r.kv("  that edge, eV", sp["edge"], ".3f")
    r.kv("  integral of Ch 6", sp["integral"], ".4f")
    for k in KIND:
        r.kv(f"rows of kind {k}", sum(1 for x in rs if x["kind"] == k), "d")
    r.save("companion/ch31/expected/ds4_ledger.txt")
    out = ["<!-- GENERATED by companion/ch31/ds4_ledger.py; do not edit. -->",
           "", "| کمیت | دو عدد و فصل آن‌ها | اختلاف | چرا؟ | گونه |",
           "|:------------|:---------------|:----------|:---------------|:---:|"]
    out += [f"| {x['q']} | {x['two']} | {x['diff']} | {x['why']} | "
            f"{KIND[x['kind']]} |" for x in rs]
    out += ["", ": کدام عددها با هم نمی‌خوانند؟ دست‌کم یک طرف هر جفت در بخش چهار به کار "
            "رفته است. عبارت درون پرانتز "
            "می‌گوید عدد از کجا آمده است. هر درصد پایه خود را دارد. نتیجه آموزشی — "
            "مقدار طراحی نیست. {#tbl-ch31-ds4-ledger}", ""]
    write_fragment("chapters/31/_31-gen-ds4-ledger.qmd", NL.join(out))

    show = ["need", "share", "row", "guide", "cycle", "cu64", "heat", "spectrum",
            "fission", "f18"]
    by = {x["key"]: x["ratio"] for x in rs}
    ds = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(ds, "ch31-ds4-spread.csv"), "w", encoding="utf-8",
              newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["row", "key", "x", "label"])
        for i, k in enumerate(show):
            x = by[k]
            w.writerow([-i, k, f"{x:.4f}", f"{x:.0f}" if x > 10 else
                        f"{x:.1f}" if x > 3 else f"{x:.2f}"])
    s = P.solve()
    with open(os.path.join(ds, "ch31-ds4-tubes.csv"), "w", encoding="utf-8",
              newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["tubes", "step", "hot", "hot_day"])
        for n in (0, 1, 2):
            w.writerow([n] + [f"{s['al'][k]['rows'][n][3] - s['al'][k]['rows'][0][3]:.1f}"
                              for k in ("step", "hot", "hot_w")])
    import ds4_cdr
    import ds4_inputs
    ds4_inputs.main()
    ds4_cdr.main()


if __name__ == "__main__":
    main()
