"""The Monte Carlo runs of the benchmark core with control rods (Chapter 15).

The runs with rods were made for the review of this chapter and are kept with
their program in research/ch15-montecarlo/. The two maps of the rods-out core
come from the review of Chapter 19 (research/ch19-montecarlo/): the same
program with real plates (meat 6.3 cm wide, 0.7 cm without fuel on each
side), so the strips and the core mean are on one basis. The earlier maps
spread the fuel over 7.7 cm and took the mean with 6.3 cm; their pair
2.4 and 1.7 came from two errors that partly cancelled. This program reads the two kinds of
result files (k of seven runs, reaction rates by position for the two flux
traps) through the register row ch15.rod_worth_monte_carlo and prints every
number the chapter uses, each with its own statistical error (one standard
deviation) and the history count. Nothing is typed by hand.

Outputs: expected/l_montecarlo.txt and the generated tables
chapters/15/_15-gen-montecarlo.qmd and chapters/15/_15-gen-traps.qmd.
"""
from __future__ import annotations

import math
import os
import re

import numpy as np

from common import R, model, cores, Report, ROOT

# Element regions of the folded map (|x| in steps of a 23rd of the pitch,
# |y| in steps of 0.35 cm): x range, y range, fuel plates in the region.
REGIONS = {
    "45 % above the trap": (0, 23, 11, 33, 92),
    "45 % half beside the trap": (11, 23, 0, 11, 23),
    "control element": (23, 46, 11, 33, 68),
    "5 % at the corner (SFE-1)": (23, 46, 33, 55, 92),
    "5 % at the edge": (46, 69, 11, 33, 92),
}
PLATES, MEAT_CM, STEP_CM = 551, 6.3, 0.35
# Plate row 11 of the half element is the plate cut by the boundary of the
# trap: it holds half its meat, so its strips are not strips of a whole plate.
# The largest strips of the half element are taken from plate row 12 on.
FIRST_WHOLE = {"45 % half beside the trap": 12}


def runs() -> dict:
    """(trap, rods) -> (k, sigma, histories) from results-k.txt."""
    out = {}
    path = os.path.join(ROOT, R("ch15.rod_worth_monte_carlo")["k_file"])
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            m = re.search(r"\bn=(\d+) .*?act=(\d+) trap=(\w+) rods=(\d*) .*k = ([\d.]+) \+- ([\d.]+)", line)
            if m:
                n, act, trap, rods, k, s = m.groups()
                out[(trap, rods)] = (float(k), float(s), int(n) * int(act))
    return out


def derived(ks: dict) -> dict:
    """Every quantity used by the chapter as a function of the seven k."""
    def w(trap, rods):                      # worth, as a positive number
        return 1 / ks[(trap, rods)] - 1 / ks[(trap, "")]
    four, one, three, pair = w("w", "0123"), w("w", "0"), w("w", "123"), w("w", "01")
    anl = R("hrr_safety11.rods_bol_drho_pct")[0] / 100
    return {
        "trap change alone, pcm": 1e5 * (1 / ks[("w", "")] - 1 / ks[("al", "")]),
        "four rods, water trap": four,
        "four rods, aluminium trap": w("al", "0123"),
        "aluminium / water bank": w("al", "0123") / four,
        "one rod": one,
        "pair 0,1 across the trap": pair,
        "three rods": three,
        "three / four": three / four,
        "share of the bank lost": 1 - three / four,
        "lost, in single-rod worths": (four - three) / one,
        "pair / sum of two singles": pair / (2 * one),
        "four / sum of four singles": four / (4 * one),
        "four rods / published, water": four / anl,
        "four rods / published, aluminium": w("al", "0123") / anl,
    }


def with_errors() -> tuple[dict, int]:
    """Values and one-sigma errors (independent runs, numerical derivative)."""
    r = runs()
    ks = {a: v[0] for a, v in r.items()}
    base = derived(ks)
    var = dict.fromkeys(base, 0.0)
    for a, (k, s, _) in r.items():
        up = derived({**ks, a: k + s})
        for q in base:
            var[q] += (up[q] - base[q]) ** 2
    return {q: (base[q], math.sqrt(var[q])) for q in base}, next(iter(r.values()))[2]


def maps() -> dict:
    """trap -> region -> (F_R, largest strip over the core mean)."""
    row, out = R("ch15.rod_worth_monte_carlo"), {}
    for trap, key in (("water", "map_water"), ("aluminium", "map_aluminium")):
        m = np.loadtxt(os.path.join(ROOT, row[key]))
        tot = m.sum()
        # four quadrants are folded on each other, so one entry is the
        # production in 4 x 0.35 cm of one plate
        mean = tot * 4 * STEP_CM / (PLATES * MEAT_CM)
        out[trap] = {}
        for name, (a, b, c, d, plates) in REGIONS.items():
            s = m[a:b, c:d]
            whole = m[FIRST_WHOLE.get(name, a):b, c:d]
            three = np.sort(whole.ravel())[-3:].mean()     # three largest strips
            out[trap][name] = (s.sum() / tot * PLATES / plates, three / mean)
    return out


def model_side() -> dict:
    """The same quantities in the chapter's two-dimensional model."""
    cm = cores.benchmark_map()
    ctrl = cores.control_positions(cm)
    w = lambda rods: -cores.worth(cm, rods)
    one, three, four = w(ctrl[:1]), w(ctrl[1:]), w(ctrl)
    pair = w([ctrl[0], ctrl[1]])
    return {"four rods, water trap": four, "one rod": one, "three rods": three,
            "three / four": three / four, "share of the bank lost": 1 - three / four,
            "lost, in single-rod worths": (four - three) / one,
            "pair / sum of two singles": pair / (2 * one),
            "four / sum of four singles": four / (4 * one)}


ROWS = [
    ("چهار میله با هم", "four rods, water trap", ".4f"),
    ("یک میله، تنها", "one rod", ".4f"),
    ("سه میله با هم", "three rods", ".4f"),
    ("سه میله به چهار میله", "three / four", ".3f"),
    ("کسری از ارزش بانک که با نبودن یک میله از دست می‌رود", "share of the bank lost", ".3f"),
    ("همین مقدار، تقسیم بر ارزش جداگانه همان میله", "lost, in single-rod worths", ".2f"),
    ("دو میله دو طرف تله شار، تقسیم بر جمع دو ارزش جداگانه", "pair / sum of two singles", ".2f"),
    ("چهار میله، تقسیم بر جمع چهار ارزش جداگانه", "four / sum of four singles", ".2f"),
]
HEAD = "<!-- GENERATED by companion/ch15/montecarlo.py; do not edit. -->\n\n"


def fragments(val, mod, mp, hist):
    out = [HEAD, "| کمیت | مدل دوبعدی ما | مونت‌کارلو |\n", "|:--|--:|--:|\n"]
    for fa, key, spec in ROWS:
        v, s = val[key]
        out.append(f"| {fa} | ${mod[key]:{spec}}$ | ${v:{spec}}\\pm{s:{spec}}$ |\n")
    out.append("\n: دو روش، یک نتیجه: نبودن یک میله حدود یک‌سوم ارزش بانک را کم می‌کند، نزدیک دو برابر ارزش "
               "جداگانه همان میله. قدر مطلق ارزش‌ها، آغاز چرخه با زنون تعادلی و تله شار پر از آب. "
               "مدل دوبعدی ما با ثابت‌های گروهی محک و نظریه پخش، و مونت‌کارلو با انرژی پیوسته، "
               f"${hist / 1e6:.0f}$ میلیون تاریخچه در هر حالت، و عدد پس از $\\pm$ خطای معیار است. "
               "نتیجه آموزشی، نه مقدار طراحی. {#tbl-ch15-mc}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-montecarlo.qmd"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("".join(out))
    names = [("مجموعه $45$ درصد، بالای تله شار", "45 % above the trap"),
             ("نیمه مجموعه $45$ درصد، کنار تله شار", "45 % half beside the trap"),
             ("مجموعه $5$ درصد در گوشه ([SFE-1]{.ltr})", "5 % at the corner (SFE-1)")]
    out = [HEAD, "| مجموعه | $F_R$، تله شار پر از آب | $F_R$، تله شار آلومینیمی | "
           "$F_RF_L$، تله شار پر از آب | $F_RF_L$، تله شار آلومینیمی |\n", "|:--|--:|--:|--:|--:|\n"]
    for fa, key in names:
        w, a = mp["water"][key], mp["aluminium"][key]
        out.append(f"| {fa} | ${w[0]:.2f}$ | ${a[0]:.2f}$ | ${w[1]:.1f}$ | ${a[1]:.1f}$ |\n")
    out.append("\n: تله شار سوخت کنار خود را عوض می‌کند و گوشه قلب را نه. محاسبه مونت‌کارلو، همان سوخت و همان "
               "نقشه سوختگی، صفحه‌های واقعی، میله‌ها بیرون از قلب. هر حاصل‌ضرب میانگین سه بخش $0.35$ سانتی‌متری "
               "از پهنای مغز سوخت واقعی است که بیشترین توان را دارند، تقسیم بر میانگین قلب. خطای آماری آن کمتر "
               "از یک درصد و خطای روش حدود سه درصد خود حاصل‌ضرب است. در نیمه مجموعه، $F_RF_L$ فقط از "
               "صفحه‌های کامل است؛ صفحه‌ای که مرز تله شار آن را از میان بریده کنار گذاشته شد. "
               "نتیجه آموزشی، نه مقدار طراحی. {#tbl-ch15-traps}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-traps.qmd"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("".join(out))


def main():
    r, (val, hist), mp, mod = runs(), with_errors(), maps(), model_side()
    rep = Report()
    rep.line("Monte Carlo of the benchmark core, start of cycle, equilibrium xenon")
    rep.line(f"(one run per state, {hist:,} active histories; errors: one sigma)")
    rep.table(["trap", "rods in", "k", "sigma", "rho pcm"],
              [["water" if t == "w" else "aluminium", rods or "none", k, s, 1e5 * model.rho(k)]
               for (t, rods), (k, s, _) in r.items()], ["s", "s", ".5f", ".5f", ".0f"])
    rep.line()
    rep.table(["quantity", "Monte Carlo", "sigma", "2D model"],
              [[q, v, s, (f"{mod[q]:.4f}" if q in mod else "-")] if abs(v) < 10 else
               [q, round(v), round(s), "-"] for q, (v, s) in val.items()],
              ["s", ".4g", ".2g", "s"])
    rep.line()
    rep.line("production by position, rods out: F_R per plate, and the mean of the")
    rep.line("three largest strips (one plate x 0.35 cm of real meat) over the core mean")
    rep.line("(551 plates x 6.3 cm); half element: whole plates only, from plate row 12")
    rep.table(["element", "F_R water", "F_R al", "RxL water", "RxL al"],
              [[n, mp["water"][n][0], mp["aluminium"][n][0], mp["water"][n][1],
                mp["aluminium"][n][1]] for n in REGIONS], ["s", ".3f", ".3f", ".2f", ".2f"])
    rep.save("companion/ch15/expected/l_montecarlo.txt")
    fragments(val, mod, mp, hist)


if __name__ == "__main__":
    main()
