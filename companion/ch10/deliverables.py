"""Chapter 10 deliverables (section u): generated tables (D-013).

  chapters/10/_10-gen-handover.qmd
    tbl-ch10-positions  fluxes at the irradiation positions of the
                        equivalent cylinder, relative and anchored to ANL
    tbl-ch10-handover   key numbers handed to later chapters

Numbers are computed here from the same functions as the lessons and
examples; ledger ids are kept in an HTML comment above each table (a
comment between table rows would end a pipe table).
"""
from __future__ import annotations

import math
import os

import numpy as np

import lessons
import lessons_v
import we12_positions
from common import (data, fuel, hrr_solve, model, trap_radius_one_position,
                    water)
from homayoun.report import ROOT

NAMES = {"trap centre": "مرکز تله شار",
         "trap average": "میانگین تله شار",
         "fuel, inner edge": "لبه درونی سوخت، کنار تله شار",
         "fuel average": "میانگین سوخت",
         "fuel, outer edge": "لبه بیرونی سوخت",
         "reflector th. peak": "بیشینه شار حرارتی در بازتابنده آب"}


def fa_num(x: float, spec: str) -> str:
    return "$" + format(x, spec) + "$"


def sci(x: float) -> str:
    m, e = f"{x:.3e}".split("e")
    return "$" + m + r"\times10^{" + str(int(e)) + "}$"


def trap_face_phi2() -> float:
    """phi_2 at the trap boundary over the fuel average (fresh fuel)."""
    sol, m = hrr_solve(trap_radius_one_position())
    i = int(np.max(np.where(sol.region == 0)[0]))
    return (model.edge_value(sol, sol.phi2, i, water().D2, fuel("bu0").D2)
            / sol.average(sol.phi2, sol.region == 1))


def positions_table() -> str:
    water_rows, _, anchor, axial = we12_positions.solve()
    edge = trap_face_phi2()
    lines = ["<!-- ledger: A-181 (equivalent cylinder), A-188; anchor D-101 -->",
             "",
             "| جایگاه | $r$ ($\\mathrm{cm}$) | $\\phi_1/\\bar\\phi_2$ | $\\phi_2/\\bar\\phi_2$ "
             "| $\\phi_1/\\phi_2$ | $\\phi_2$ میانگین محوری | $\\phi_2$ میانه ارتفاع |",
             "|----------|----|----|----|----|--------|--------|"]
    for name, p1, p2, x in water_rows:
        r = "—" if math.isnan(x) else fa_num(x, ".2f")
        lines.append(f"| {NAMES[name]} | {r} | {fa_num(p1, '.3f')} | "
                     f"{fa_num(p2, '.3f')} | {fa_num(p1 / p2, '.3f')} | "
                     f"{sci(p2 * anchor)} | {sci(p2 * anchor / axial)} |")
    lines += ["",
              ": شار دو گروه در شش جای استوانه هم‌ارز، از مدل با سوخت تازه و "
              "بازتابنده آب، نسبت به میانگین $\\phi_2$ سوخت. «لبه» یعنی وسط "
              "اولین سلول سوخت، نیم میلی‌متر درون آن؛ در خود مرز تله شار "
              "نسبت $\\phi_2$ برابر " + fa_num(edge, ".3f") + " است. دو ستون آخر مقدار "
              "مطلق شار با لنگر [ANL]{.ltr} در آغاز چرخه است، $10\\ \\mathrm{MW}$، "
              "به $\\mathrm{cm^{-2}\\,s^{-1}}$. نتیجه آموزشی — مقدار "
              "طراحی نیست. {#tbl-ch10-positions}", ""]
    return "\n".join(lines)


def sigma_eff() -> float:
    """S_eff of lesson h (lesson_h_load.txt, written by lessons.py)."""
    path = os.path.join(ROOT, "companion", "ch10", "expected",
                        "lesson_h_load.txt")
    for line in open(path, encoding="utf-8"):
        if line.startswith("S_eff"):
            return float(line.split()[-2])
    raise ValueError("S_eff not found")


def handover_table() -> str:
    f = fuel("bu0")
    l1, l2, m2 = model.lengths(f)
    w = water()
    wl1, wl2, _ = model.lengths(w)
    fac, phith = lessons.ch06_trap_factor()
    c6 = lessons_v.ch06_values()
    anc = lessons.anchor()
    rows = [
        ("$k_\\infty$ سوخت تازه (بازسازی از ثابت‌های [EIR]{.ltr})",
         fa_num(model.kinf(f), ".4f"), "فصل‌های ۱۱، ۱۴، ۱۵", "@sec-ch10-b-constants"),
        ("$L_1^2$، $L_2^2$، $M^2$ سوخت تازه ($\\mathrm{cm^2}$)",
         fa_num(l1, ".2f") + "، " + fa_num(l2, ".3f") + "، " + fa_num(m2, ".2f"),
         "فصل‌های ۱۱، ۱۵", "@sec-ch10-b-constants"),
        ("$L_1$، $L_2$ آب ($\\mathrm{cm}$)",
         fa_num(math.sqrt(wl1), ".2f") + "، " + fa_num(math.sqrt(wl2), ".2f"),
         "فصل‌های ۲۶، ۳۱", "@sec-ch10-b-constants"),
        ("نسبت $\\phi_2$ میانگین تله شار به میانگین سوخت: مدل با سوخت تازه، "
         "و [ANL]{.ltr} در آغاز چرخه",
         fa_num(anc["trap_ratio"], ".3f") + " و "
         + fa_num(data.reg("hrr_anl.flux_leu_bol")[4]
                  / data.reg("hrr_anl.flux_leu_bol")[3], ".3f"),
         "فصل‌های ۲۵، ۲۶", "@exm-ch10-we3"),
        ("نسبت $\\phi_\\mathrm{th}$ میانگین تله شار به میانگین سوخت، یعنی "
         "نسبت سهم ماکسولی آهنگ فعال‌سازی، از [ANL]{.ltr}",
         fa_num(c6["trap_th"] / c6["core_th"], ".2f"), "فصل‌های ۲۵، ۲۶",
         "@sec-ch10-h-positions"),
        ("ضریب تبدیل $\\phi_\\mathrm{th}/\\phi_2$ در تله شار، از فصل @sec-ch06",
         fa_num(fac, ".4f"), "فصل‌های ۲۵، ۲۶", "@sec-ch10-h-positions"),
        ("سطح مقطع مؤثر تله شار، $\\Sigma_\\mathrm{eff}$ ($\\mathrm{cm^{-1}}$)",
         fa_num(sigma_eff(), ".4f"), "فصل‌های ۱۱، ۱۵، ۱۸، ۲۶", "@sec-ch10-h-load"),
        ("نسبت میانگین محوری شار به مقدار میانه ارتفاع",
         fa_num(anc["axial"], ".4f"), "فصل‌های ۱۸، ۱۹، ۲۳", "@exm-ch10-axial"),
    ]
    lines = ["<!-- ledger: D-100 (EIR constants), D-101 (anchor), A-185 -->",
             "",
             "| کمیت | مقدار | در کدام فصل به کار می‌رود | کجا به دست آمد |",
             "|:----------------|:------|:------|:------|"]
    for q, v, who, where in rows:
        lines.append(f"| {q} | {v} | {who} | {where} |")
    lines += ["",
              ": عددهایی که فصل ۱۰ به فصل‌های بعد می‌دهد. نتیجه آموزشی — مقدار "
              "طراحی نیست. {#tbl-ch10-handover}", ""]
    return "\n".join(lines)


def main():
    text = ("<!-- generated by companion/ch10/deliverables.py; do not edit -->\n\n"
            + positions_table() + "\n" + handover_table())
    path = os.path.join(ROOT, "chapters", "10", "_10-gen-handover.qmd")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    print("wrote", path)


if __name__ == "__main__":
    main()
