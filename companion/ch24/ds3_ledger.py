"""DS-III task 8: which numbers of Part III do not agree, and why.

Every number is taken from the task programs, which read the owner chapters
by name. A row holds two values of one quantity, the difference WITH its
percentage base, the cause, and the kind of cause:
  basis (one quantity, other inputs: flow, factor or history), definition (a
  ratio or a quantity defined in two ways), core (two states of the core),
  relation (two published relations), model (two ways of calculating).
`cure` says what would settle the row: write (name the basis, definition or
core), calculate (a fuller calculation), measure (an experiment).

Writes expected/ds3_ledger.txt, chapters/24/_24-gen-ds3-ledger.qmd
(table tbl-ch24-ds3-ledger) and the data of the two studio figures,
diagrams/data/ch24-ds3-spread.csv and ch24-ds3-wall.csv.
"""
from __future__ import annotations

import csv
import os

from ds3_lib import (R, ROOT, Report, pct_of, read_kv, read_row, sci,
                     write_fragment)
import ds3_decay
import ds3_flow
import ds3_materials

KIND = {"basis": "پایه", "definition": "تعریف", "core": "قلب",
        "relation": "رابطه", "model": "مدل", "none": "—"}


def m(x: float, spec: str) -> str:
    return f"${x:{spec}}$"


def pct(x: float, spec: str = ".1f") -> str:
    """Signed percentage as inline math."""
    return f"${x:+{spec}}$ درصد"


# [start: rows]
def rows() -> list[dict]:
    """q: quantity; ch: chapters; a, b: the two values; d: difference and its
    base (None for a pure ratio); kind; and the Persian cells of the table."""
    fl, dc, ma = ds3_flow.solve(), ds3_decay.solve(), ds3_materials.solve()
    v, rr, h21, h19 = fl["v"], fl["rises"], fl["h21"], fl["h19"]
    be, ou = fl["two"]["bench"], fl["two"]["ours"]
    spec19 = fl["plates"]["spec hot plate"]["T_wall_max_C"]
    dwater = fl["loc"]["bulk"] - fl["loc19"]["bulk"]
    dfilm = fl["loc"]["film"] - fl["loc19"]["film"]
    w19 = read_kv(19, "l_hot", "wall with it: 38 + F (water + film)")
    anl, on20 = fl["anl"][0], fl["lad"]["Ch 20 v"][1]
    on551 = fl["lad"]["551 v, no bulk"][1]
    w_al = fl["plates"]["ANL limiting plate"]["T_wall_max_C"]
    all1h, fp1h = dc["total"]["1 h"], dc["src"]["1 h"][1]
    s40, s30 = dc["src"]["1 h"][0], dc["ww23"][3600][1]
    ww1h = float(read_row(22, "l_waywigner_c", "1 h")[2])
    lof = dc["bench"]["25 s"]
    g1 = read_kv(23, "l_compare", "model trap Al / scaled RSG-GAS")
    g2 = read_kv(23, "l_compare", "model core water / scaled OSIRIS max")
    ox = ma["ox"]["bench"]["life"]
    he, hf = ma["be"]["out"][96][4], 1e3 * ma["be"]["hfir"][96]
    c = "@sec-ch"
    return [
        dict(q="water speed, inner channel, m/s", a=v["inner"], b=v["equal"],
             d=pct_of(v["equal"], v["inner"]), base="network value",
             kind="basis", cure="write", fa="سرعت آب کانال درونی، [m/s]{.ltr}",
             two=f"{m(v['inner'], '.3f')} ({c}20)؛ {m(v['equal'], '.3f')} "
                 "(سهم برابر)",
             diff=f"{pct(pct_of(v['equal'], v['inner']), '.1f')}، بر پایه "
                  "عدد شبکه",
             why="عدد دوم همه دبی حلقه را به $551$ سهم برابر تقسیم می‌کند"),
        dict(q="water rise of the mean channel, K", a=rr["elements"],
             b=rr["ch19"], d=pct_of(rr["ch19"], rr["elements"]),
             base="element flow", kind="basis", cure="write",
             fa="گرم شدن آب، [K]{.ltr}",
             two=f"{m(rr['elements'], '.2f')} (دبی مجموعه‌ها)؛ "
                 f"{m(rr['ch19'], '.2f')} (کانال درونی)",
             diff=f"{pct(pct_of(rr['ch19'], rr['elements']), '.1f')}، بر پایه "
                  "دبی مجموعه‌ها",
             why="بخشی از آب مجموعه‌ها از شکاف‌های جاذب مجموعه‌های کنترل و از "
                 "کانال‌های بیرونی می‌گذرد؛ سهم کانال درونی کمتر است"),
        dict(q="wall maximum, benchmark factors, C", a=be["Tw"], b=spec19,
             d=spec19 - be["Tw"], base="K", kind="basis", cure="write",
             fa="بیشینه دمای دیواره با ضریب‌های محک، [°C]{.ltr}",
             two=f"{m(be['Tw'], '.2f')} ({c}21)؛ {m(spec19, '.2f')} ({c}19)",
             diff=f"{m(be['Tw'] - spec19, '.2f')} کلوین: {m(dwater, '.2f')} "
                  f"از آب و {m(dfilm, '.2f')} از افت دمای لایه مرزی",
             why="فصل @sec-ch19 ضریب مهندسی $1.2$ را به کار نبرده است"),
        dict(q="wall maximum: specified against computed factors, C",
             a=ou["Tw"], b=be["Tw"], d=be["Tw"] - ou["Tw"], base="K",
             kind="definition", cure="write",
             fa="بیشینه دمای دیواره کانال داغ، [°C]{.ltr}",
             two=f"{m(ou['Tw'], '.2f')} (قلب ما)؛ {m(be['Tw'], '.2f')} "
                 "(ضریب‌های محک)",
             diff=f"{m(ou['Tw'] - be['Tw'], '.2f')} کلوین: "
                  f"{m(ou['Tb'] - be['Tb'], '.2f')} از آب و "
                  f"{m(ou['film'] - be['film'], '.2f')} از افت دمای لایه مرزی",
             why="یکی ضریب‌های مشخصات محک است و دیگری ضریب‌های حساب‌شده قلب "
                 "ما"),
        dict(q="hottest wall of two cores, Ch 19, without 1.2, C", a=w19,
             b=w_al, d=w_al - w19, base="K", kind="core", cure="write",
             fa="بیشینه دمای دیواره در فصل @sec-ch19، بدون ضریب $1.2$، "
             "[°C]{.ltr}",
             two=f"{m(w19, '.1f')} (تله شار پر از آب)؛ {m(w_al, '.1f')} "
                 "(بلوک آلومینیمی در تله شار)",
             diff=f"{m(w19 - w_al, '.1f')} کلوین",
             why="دو حالت قلب: آب درون تله شار توان صفحه کناری را بیشتر "
                 "می‌کند"),
        dict(q="the plate beside the trap, without 1.2, C", a=ou["Tw_no_eng"],
             b=w19, d=w19 - ou["Tw_no_eng"], base="K", kind="model",
             cure="calculate",
             fa="همان صفحه کنار تله شار، بدون ضریب $1.2$، [°C]{.ltr}",
             two=f"{m(ou['Tw_no_eng'], '.1f')} ({c}21)؛ {m(w19, '.1f')} "
                 f"({c}19)",
             diff=f"{m(w19 - ou['Tw_no_eng'], '.1f')} کلوین",
             why="فصل @sec-ch19 $h$ را در طول کانال ثابت گرفته است؛ گرم شدن آب "
                 "را هم در $2.10$ ضرب کرده است، نه در $1.9$"),
        dict(q="form loss of the core, kPa", a=fl["dp"]["form20"],
             b=fl["dp"]["form22"], d=pct_of(fl["dp"]["form22"],
                                            fl["dp"]["form20"]),
             base="Ch 20", kind="basis", cure="write",
             fa="افت فشار موضعی قلب، [kPa]{.ltr}",
             two=f"{m(fl['dp']['form20'], '.2f')} ({c}20)؛ "
                 f"{m(fl['dp']['form22'], '.2f')} ({c}22)",
             diff=f"{pct(pct_of(fl['dp']['form22'], fl['dp']['form20']), '.0f')}"
                  "، بر پایه فصل @sec-ch20",
             why=f"افت فشار کل در هر دو ${fl['dp']['core']:.2f}$ است. فصل "
                 "@sec-ch22 همه کانال‌ها را با سرعت $3.400$ یکسان گرفته است و "
                 "سهم اصطکاک بیشتر شده است"),
        dict(q="ONB power ratio, published against ours", a=anl, b=on20,
             d=pct_of(on20, anl), base="ANL", kind="model", cure="write",
             fa="نسبت توان آغاز جوشش هسته‌ای، با ضریب‌های [ANL]{.ltr}",
             two=f"{m(anl, '.2f')} ([ANL]{{.ltr}})؛ {m(on20, '.2f')} تا "
                 f"{m(on551, '.2f')} (کتاب، با چهار انتخاب)",
             diff=f"{pct(pct_of(on20, anl))} تا {pct(pct_of(on551, anl))}، بر "
                  "پایه [ANL]{.ltr}",
             why="منبع نمی‌گوید [ANL]{.ltr} ضریب $1.58$ را کجا گذاشته و کدام "
                 "سرعت را به کار برده است؛ همین دو انتخاب عدد ما را از "
                 f"{m(on20, '.2f')} تا {m(on551, '.2f')} می‌برند"),
        dict(q="CHF flux ratio of our channel: two relations", a=ou["mirshak"],
             b=ou["sk"], d=None, base=None, kind="relation", cure="measure",
             fa="نسبت شار گرمای بحرانی، قلب ما",
             two=f"{m(ou['mirshak'], '.2f')} (میرشاک)؛ {m(ou['sk'], '.2f')} "
                 "(سودو–کامیناگا)",
             diff=f"{m(ou['mirshak'] / ou['sk'], '.1f')} برابر",
             why="دو رابطه از دو دسته آزمایش با کانال‌ها و سرعت‌های متفاوت"),
        dict(q="S-K for our channel: flux ratio or power ratio", a=ou["sk"],
             b=ou["r_sat"], d=None, base=None, kind="definition",
             cure="write",
             fa="همان نسبت با رابطه سودو–کامیناگا، قلب ما",
             two=f"{m(ou['sk'], '.2f')} (نسبت شار گرما)؛ "
                 f"{m(ou['r_sat'], '.2f')} (نسبت توان، تا اشباع خروجی)",
             diff=f"{m(ou['r_sat'] / ou['sk'], '.2f')} برابر",
             why="نسبت اول شار گرمای بحرانی را بر بیشینه شار گرما تقسیم می‌کند؛ "
                 "دومی توانی است که خروجی را به اشباع می‌رساند. میانگین به جای "
                 "بیشینه، سهم گرمایی که از دیواره می‌گذرد و دو ضریب $2.10$ و "
                 "$1.9$ این فاصله را می‌سازند"),
        dict(q="decay heat at 1 h: fission products or all, kW", a=all1h,
             b=fp1h, d=pct_of(fp1h, all1h), base="all", kind="definition",
             cure="write",
             fa="گرمای واپاشی یک ساعت پس از خاموشی، [kW]{.ltr}",
             two=f"{m(all1h, '.1f')} (همه)؛ {m(fp1h, '.1f')} (پاره‌های شکافت)",
             diff=f"{pct(pct_of(fp1h, all1h))}، بر پایه همه گرما",
             why="واپاشی $^{239}\\mathrm{U}$ و $^{239}\\mathrm{Np}$ در یکی "
                 "هست و در دیگری نیست"),
        dict(q="decay heat at 1 h: summation against Way-Wigner, P/P0",
             a=s40, b=ww1h, d=pct_of(ww1h, s40), base="summation",
             kind="relation", cure="calculate",
             fa="گرمای پاره‌های شکافت در همان لحظه، کسری از توان",
             two=f"{m(s40, '.5f')} (جمع‌زنی)؛ {m(ww1h, '.5f')} (وی–ویگنر)",
             diff=f"{pct(pct_of(ww1h, s40))}، بر پایه جمع‌زنی",
             why="وی–ویگنر یک رابطه ساده برای همه پاره‌هاست؛ جمع‌زنی گرمای هر "
                 "پاره شکافت را جداگانه حساب می‌کند و با هم جمع می‌زند"),
        dict(q="decay heat at 1 h: 40.14 d against 30 d of operation, P/P0",
             a=s40, b=s30, d=pct_of(s30, s40), base="40.14 d", kind="basis",
             cure="write", fa="همان، با جمع‌زنی",
             two=f"{m(s40, '.5f')} ($40.14$ روز کار)؛ {m(s30, '.5f')} ($30$ "
                 "روز)",
             diff=f"{pct(pct_of(s30, s40))}، بر پایه $40.14$ روز",
             why="تاریخچه کار رآکتور یکی نیست"),
        dict(q="slow loss of flow from 12 MW: hottest fuel, C", a=lof[1],
             b=lof[2], d=lof[1] - lof[2], base="K", kind="model",
             cure="calculate",
             fa="بیشینه دمای سوخت در گذرای کند محک، از $12$ مگاوات، "
             "[°C]{.ltr}",
             two=f"{m(lof[1], '.1f')} (کتاب)؛ {m(lof[2], '.1f')} "
                 "([ANL]{.ltr})",
             diff=f"${lof[1] - lof[2]:+.1f}$ کلوین",
             why="برآورد ما ضریب‌ها را روی دمای میانگین قلب می‌گذارد؛ "
                 "[ANL]{.ltr} کانال داغ را حساب کرده است. عددها قله تا دبی $15$ "
                 "درصدند، و در همان گذرا آب خروجی مدل ما "
                 f"{m(lof[4] - lof[3], '.1f')} کلوین خنک‌تر از [ANL]{{.ltr}} "
                 "است"),
        dict(q="gamma heating: model / scaled measurement", a=1.0, b=g1,
             c=g2, d=pct_of(g1, 1.0), base="scaled measurement", kind="model",
             cure="measure",
             fa="گرمایش گاما، نسبت مدل به اندازه‌گیری مقیاس‌شده",
             two=f"{m(g1, '.3f')} ([RSG-GAS]{{.ltr}})؛ {m(g2, '.3f')} "
                 "([OSIRIS]{.ltr})",
             diff=f"{pct(pct_of(g1, 1.0))} و {pct(pct_of(g2, 1.0))}، بر پایه "
                  "اندازه‌گیری",
             why="دو رآکتور دیگر، که فقط با چگالی توان به این قلب مقیاس "
                 "شده‌اند"),
        dict(q="oxide at end of life, benchmark factors, um", a=ox["griess"],
             b=ox["pawel"], d=None, base=None, kind="relation",
             cure="measure",
             fa="ضخامت اکسید در پایان عمر سوخت، ضریب‌های محک، [µm]{.ltr}",
             two=f"{m(ox['griess'], '.1f')} (گریس)؛ {m(ox['pawel'], '.2f')} "
                 "(پاول)",
             diff=f"{m(ox['griess'] / ox['pawel'], '.0f')} برابر",
             why="هر دو رابطه بیرون از گستره آزمایش خود به کار رفته‌اند، و "
                 "$\\mathrm{pH}$ آن دو دسته آزمایش هم یکی نیست"),
        dict(q="fission density at discharge, 1/cm3", a=ma["f24"],
             b=ma["f19"], d=pct_of(ma["f19"], ma["f24"]), base="Ch 24",
             kind="model", cure="calculate",
             fa="چگالی شکافت در تخلیه، [cm⁻³]{.ltr}",
             two=f"{sci(ma['f24'], 3)} ({c}24)؛ {sci(ma['f19'], 3)} ({c}19)",
             diff=f"{pct(pct_of(ma['f19'], ma['f24']))}، بر پایه فصل "
                  "@sec-ch24",
             why="فصل @sec-ch19 شکافت پلوتونیم را نمی‌شمرد، که عدد را کم می‌کند، "
                 "و سهم گیراندازی را کمتر می‌گیرد، که آن را زیاد می‌کند؛ اثر "
                 "اول بزرگ‌تر است"),
        dict(q="He-3 after 96 d of shutdown, pcm", a=he, b=hf,
             d=pct_of(he, hf), base="HFIR", kind="model", cure="calculate",
             fa="هلیم ۳ پس از $96$ روز خاموشی، [pcm]{.ltr}",
             two=f"{m(he, '.0f')} (مدل کتاب)؛ {m(hf, '.0f')} "
                 "([HFIR]{.ltr}، محاسبه منتشرشده)",
             diff=f"{pct(pct_of(he, hf), '.0f')}، بر پایه [HFIR]{{.ltr}}",
             why="بازتابنده و طیف آن رآکتور با تیغه ما یکی نیست؛ پس از $384$ "
                 "روز دو عدد نزدیک‌اند، چون دو منحنی از هم می‌گذرند"),
        dict(q="element size against lattice pitch", a=None, b=None, d=None,
             base=None, kind="none", cure=None, fa="مقطع مجموعه سوخت و گام شبکه، "
             "[mm]{.ltr}",
             two="$" + str(R("hrr.element_size")).replace(" x ", "\\times ")
                 + "$؛ $" + str(R("hrr.pitch")).replace(" x ", "\\times ")
                 + "$",
             diff="ناهمخوانی نیست",
             why="دو کمیت‌اند: آب میان مجموعه‌ها در گام شبکه هست و در مقطع "
                 "مجموعه نیست"),
    ]
# [end: rows]


def spread() -> list[tuple[int, str, float]]:
    """Largest over smallest published or computed answer, one per quantity."""
    r = {x["q"]: x for x in rows()}

    def q(key: str) -> float:
        x = next(v for k, v in r.items() if k.startswith(key))
        a, b = abs(x["a"]), abs(x["b"])
        return max(a, b) / min(a, b)

    return [(0, "oxide", q("oxide at end")), (-1, "chf", q("CHF flux")),
            (-2, "form", q("form loss")), (-3, "he3", q("He-3")),
            (-4, "decay", q("decay heat at 1 h: summation")),
            (-5, "speed", q("water speed")),
            (-6, "rise", q("water rise")),
            (-7, "fission", q("fission density"))]


def write_csv() -> None:
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, "ch24-ds3-spread.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["row", "key", "x", "label"])
        for i, key, x in spread():
            w.writerow([i, key, f"{x:.4f}", f"{x:.3g}"])
    two = ds3_flow.solve()["two"]
    with open(os.path.join(folder, "ch24-ds3-wall.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["row", "inlet", "water", "film", "gap"])
        for i, k in ((1, "ours"), (0, "bench")):
            t = two[k]
            w.writerow([i, f"{t['t_in']:.2f}", f"{t['Tb'] - t['t_in']:.2f}",
                        f"{t['film']:.2f}", f"{t['gap']:.2f}"])


def fragment(rs: list[dict]) -> str:
    t = ["<!-- GENERATED by companion/ch24/ds3_ledger.py; do not edit. -->\n\n",
         "| کمیت | دو عدد و فصل آن‌ها | اختلاف | چرا؟ | گونه |\n",
         "|:------------|:----------------|:-----------|:--------------|:---:|"
         "\n"]
    t += [f"| {x['fa']} | {x['two']} | {x['diff']} | {x['why']} | "
          f"{KIND[x['kind']]} |\n" for x in rs]
    t.append("\n: کدام عددهای بخش سه با هم نمی‌خوانند؟ عبارت درون پرانتز می‌گوید "
             "عدد از کجا آمده است: شماره فصل، نام رابطه، نام کانال یا نام مرجع. "
             "هر درصد پایه خود را دارد. "
             "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch24-ds3-ledger}\n")
    return "".join(t)


def main():
    rs = rows()
    r = Report()
    r.line("DS-III task 8: numbers of Part III that do not agree")
    r.kv("rows", len(rs))
    for k in KIND:
        r.kv(f"  kind {k}", sum(1 for x in rs if x["kind"] == k))
    for k in ("write", "calculate", "measure"):
        r.kv(f"  settled by: {k}", sum(1 for x in rs if x["cure"] == k))
    for x in rs:
        r.line()
        r.line(x["q"][:70])
        if x["a"] is None:
            continue
        r.kv("  first value", x["a"], ".5g")
        r.kv("  second value", x["b"], ".5g")
        if x["d"] is not None:
            unit = "K" if x["base"] == "K" else f"% (base: {x['base']})"
            r.kv("  second minus first", x["d"], "+.2f", unit)
        else:
            r.kv("  ratio, larger / smaller", max(x["a"], x["b"])
                 / min(x["a"], x["b"]), ".3g")
    r.line()
    r.line("figure ch24-ds3-spread: largest / smallest answer")
    for _, key, val in spread():
        r.kv(f"  {key}", val, ".3f")
    r.save("companion/ch24/expected/ds3_ledger.txt")
    write_csv()
    write_fragment("chapters/24/_24-gen-ds3-ledger.qmd", fragment(rs))


if __name__ == "__main__":
    main()
