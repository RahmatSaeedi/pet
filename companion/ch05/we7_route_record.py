"""Route-selection record (lesson g-routes, CDR section 1.4): every product
of the provisional list (A-003) plus two comparison nuclides (N-13, Sr-82),
its supply class, the routes that exist, the baseline choice under the
first feasible MCDA option (WE 5-3) and its backup.

Supply class: the road radius at the largest total decay-factor cap
(WE 5-1); the Chapter 1 t10 rule gives the same classes for these products
(both are printed). Writes the printed record and two book tables:
chapters/05/_05-gen-routes.qmd (record; the rows of STUDIO are left for the
reader, task 3 of DS-I) and _05-gen-products.qmd (the complete list with
classes, choices and backups, in the model answer of DS-I).
"""
from __future__ import annotations

import math
import os

from common import data, model
from homayoun.report import Report, ROOT
import we3_mcda

# product -> (on list, routes (Latin), choice, backup, chapters that verify)
ROUTES = {
    "F-18": (True, "18O(p,n)", "سیکلوترون پردیس", "تأمین‌کننده منطقه‌ای", "28, 29"),
    "C-11": (True, "14N(p,a)", "سیکلوترون پردیس", "ندارد", "29"),
    "Ga-68": (True, "Ge-68 generator; 68Zn(p,n)", "ژنراتور",
              "سیکلوترون پردیس", "4, 29"),
    "Cu-64": (True, "64Ni(p,n); 63Cu(n,g); 64Zn(n,p)", "سیکلوترون پردیس",
              "خرید", "25, 29"),
    "Zr-89": (True, "89Y(p,n)", "خرید", "سیکلوترون پردیس", "29"),
    "Lu-177": (True, "176Lu(n,g); 176Yb(n,g)177Yb", "خرید، دو تأمین‌کننده",
               "تأمین‌کننده دوم", "25"),
    "I-131": (True, "130Te(n,g)131Te", "خرید، دو تأمین‌کننده", "تأمین‌کننده دوم",
              "25"),
    "Mo-99": (True, "98Mo(n,g); fission (concept)", "خرید ژنراتور",
              "تأمین‌کننده دوم", "27"),
    "N-13": (False, "16O(p,a)", "سیکلوترون پردیس",
             "ندارد", "29"),
    "Sr-82": (False, "85Rb(p,4n) above 31 MeV", "خرید ژنراتور",
              "تأمین‌کننده دوم", "3, 4"),
}
STUDIO = ("Zr-89", "I-131")          # choice and backup are the reader's work
CLASS_FA = {"in-house": "فقط در محل", "regional": "منطقه‌ای",
            "national": "ملی و بین‌المللی"}


# the same names and reactions as the book prints them (math, raw strings)
NAME_TEX = {
    "F-18": r"$^{18}\mathrm{F}$", "C-11": r"$^{11}\mathrm{C}$",
    "Ga-68": r"$^{68}\mathrm{Ga}$", "Cu-64": r"$^{64}\mathrm{Cu}$",
    "Zr-89": r"$^{89}\mathrm{Zr}$", "Lu-177": r"$^{177}\mathrm{Lu}$",
    "I-131": r"$^{131}\mathrm{I}$",
    "Mo-99": r"$^{99}\mathrm{Mo}$ / $^{99\mathrm{m}}\mathrm{Tc}$",
    "N-13": r"$^{13}\mathrm{N}$", "Sr-82": r"$^{82}\mathrm{Sr}$ / $^{82}\mathrm{Rb}$",
}
ROUTES_TEX = {
    "F-18": r"$^{18}\mathrm{O}(p,n)$", "C-11": r"$^{14}\mathrm{N}(p,\alpha)$",
    "Ga-68": r"ژنراتور؛ $^{68}\mathrm{Zn}(p,n)$",
    "Cu-64": r"$^{64}\mathrm{Ni}(p,n)$؛ $^{63}\mathrm{Cu}(n,\gamma)$؛ $^{64}\mathrm{Zn}(n,p)$",
    "Zr-89": r"$^{89}\mathrm{Y}(p,n)$",
    "Lu-177": r"$^{176}\mathrm{Lu}(n,\gamma)$؛ $^{176}\mathrm{Yb}(n,\gamma)$ و واپاشی",
    "I-131": r"$^{130}\mathrm{Te}(n,\gamma)$ و واپاشی",
    "Mo-99": r"$^{98}\mathrm{Mo}(n,\gamma)$؛ شکافت (فقط مفهومی)",
    "N-13": r"$^{16}\mathrm{O}(p,\alpha)$",
    "Sr-82": r"$^{85}\mathrm{Rb}(p,4n)$، بیش از ۳۱ مگاالکترون‌ولت",
}


def life_fa(h: float) -> str:
    """Half-life as a person says it: minutes, hours or days."""
    if h < 3:
        return f"{fa(f'{60 * h:.0f}')} دقیقه"
    if h < 100:
        return f"{fa(f'{h:.1f}').replace('.', '٫') if h < 20 else fa(f'{h:.0f}')} ساعت"
    return f"{fa(f'{h / 24:.1f}').replace('.', '٫')} روز"


def t10_class(name: str) -> str:
    """Chapter 1 rule: time to 10 % under 1.5 h / 1.5-24 h / over 24 h."""
    t10 = data.half_life(name, "h") * math.log2(10.0)
    return "in-house" if t10 < 1.5 else ("regional" if t10 < 24 else "national")


def supply_class(name: str) -> str:
    """Radius rule (WE 5-1): radius 0 -> in-house; within the 4 h road
    limit -> regional; beyond it, or a nuclide without a PET process time
    (days-long parents) -> national."""
    proc = data.reg("route.process_to_dispatch_min")
    if name not in proc:
        return "national"
    f_max = data.reg("route.overfill_limits")[-1]
    t_tr = model.max_transport_time(data.half_life(name, "min"), f_max, proc[name],
                                    data.reg("route.wait_before_injection_min"))
    radius = model.delivery_radius(t_tr / 60.0, data.reg("route.road_speed_kmh"))
    limit = data.reg("route.road_hours_max") * data.reg("route.road_speed_kmh")
    return "in-house" if radius <= 0 else ("regional" if radius <= limit else "national")


# [start: solve]
def solve():
    s, w, total, *_ = we3_mcda.solve()
    feas = we3_mcda.FEAS
    winner = "ABC"[feas[int(total[feas].argmax())]]
    rows = []
    for p, (on, routes, choice, backup, ch) in ROUTES.items():
        rows.append((p, on, data.half_life(p, "h"), supply_class(p),
                     t10_class(p), routes, choice, backup, ch))
    return winner, rows
# [end: solve]


def fa(s: str) -> str:
    return s.translate(str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹"))


def main():
    winner, rows = solve()
    r = Report()
    r.line(f"Route record under option {winner} (first feasible option)")
    r.table(["product", "list", "T1/2 h", "radius class", "t10 class"],
            [[p, "yes" if on else "no", h, c, c10]
             for p, on, h, c, c10, *_ in rows], ["s", "s", ".4g", "s", "s"])
    r.kv("classes agree for every product",
         all(x[3] == x[4] for x in rows))
    r.save("companion/ch05/expected/we7_route_record.txt")
    lines = ["<!-- GENERATED by companion/ch05/we7_route_record.py; do not edit. -->", "",
             "| محصول | مسیرهای ممکن | انتخاب | پشتیبان | فصل وارسی |",
             "|:----|:---------|:------|:------|:---:|"]
    for p, on, h, c, c10, rt, ch, b, v in rows:
        name = NAME_TEX[p]
        if p in STUDIO:
            ch, b = "کارگاه، کار ۳", "کارگاه، کار ۳"
        lines.append(f"| {name} | {ROUTES_TEX[p]} | {ch} | {b} | "
                     f"{fa(v).replace(', ', '، ')} |")
    lines += ["", ": سند انتخاب مسیر: هشت محصول پردیس و، در دو سطر آخر، دو محصول برای مقایسه. سطرهای "
              r"$^{89}\mathrm{Zr}$ و $^{131}\mathrm{I}$ را شما در کارگاه پر می‌کنید. {#tbl-ch05-routes}", ""]
    with open(os.path.join(ROOT, "chapters", "05", "_05-gen-routes.qmd"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    prod = ["<!-- GENERATED by companion/ch05/we7_route_record.py; do not edit. -->", "",
            "| محصول | نیمه‌عمر | رده تأمین | مسیر | پشتیبان |", "|:---|:---|:----|:-----|:-----|"]
    for p, on, h, c, c10, rt, ch, b, v in rows:
        if on:
            prod.append(f"| {NAME_TEX[p]} | {life_fa(h)} | {CLASS_FA[c]} | {ch} | {b} |")
    prod += ["", ": فهرست موقت محصولات پردیس، با مسیر و پشتیبان هر کدام. {#tbl-ch05-products}", ""]
    with open(os.path.join(ROOT, "chapters", "05", "_05-gen-products.qmd"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(prod))


if __name__ == "__main__":
    main()
