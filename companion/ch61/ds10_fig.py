r"""DS-X figures: writes diagrams/ch61-ds10-day.tex and diagrams/ch61-ds10-delay.tex from the functions of the studio."""
import os

import ds10_day as d
import ds10_turn as t
from homayoun.report import ROOT

SRC = "% Written by companion/ch61/ds10_fig.py; do not edit."


def put(name, lines):
    with open(os.path.join(ROOT, "diagrams", name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join([SRC, r"\input{_preamble}", r"\begin{document}", *lines, r"\end{document}", ""]))


def stair(points, end):
    """[(x, y)] to the corner points of a staircase that ends at x = end."""
    out = []
    for i, (x, y) in enumerate(points):
        out += [(x, y), (points[i + 1][0] if i + 1 < len(points) else end, y)]
    return " ".join(f"({x:.2f},{y})" for x, y in out)


def day():
    x = {p: v[1] for p, v in d.day(d.BASE, d.BEAM).items()}
    b, syn = d.BEAM, int(d.STAGE["transfer"] + d.STAGE["synthesis"])
    up = [(-b * (1 - i / 10), d.SAT * (1 - d.factor(b * i / 10))) for i in range(11)]
    down = [(m, d.activity(m)) for m in range(0, syn, 5)] + [(syn - 0.01, d.EOB * d.factor(syn))] + [(m, d.activity(m)) for m in (syn, 45, 55, 65, 75, 90, 105, 120)]
    ticks = r"xtick={-30,0,30,60,90,120}, xticklabels={$9{:}30$,$10{:}00$,$10{:}30$,$11{:}00$,$11{:}30$,$12{:}00$}"
    lines = [rf"\draw[cInkB, line width=0.6pt, densely dashed] (axis cs:{m},%s) -- (axis cs:{m},%s);" for m in (0, d.FILLED, d.DOOR)]
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth, font=\small]",
           rf"\begin{{axis}}[bookplot, name=top, width=124mm, height=40mm, xmin=-35, xmax=120, ymin=0, ymax=62, {ticks}, ytick={{0,10,20,30,40,50}}, ylabel={{فعالیت ($\mathrm{{GBq}}$)}}]",
           r"\addplot[s1] coordinates {" + " ".join(f"({m:.2f},{a:.2f})" for m, a in up + down) + "};", *[ln % (0, 53) for ln in lines],
           r"\node[anchor=south, text=cInk] at (axis cs:0,53) {خاموش شدن باریکه};", rf"\node[anchor=south, text=cInk] at (axis cs:{d.FILLED},53) {{پر شدن ویال‌ها}};",
           rf"\node[anchor=south, text=cInk] at (axis cs:{d.DOOR},53) {{خروج خودروها}};", r"\end{axis}",
           rf"\begin{{axis}}[bookplot, at={{(top.below south west)}}, anchor=above north west, yshift=-3mm, width=124mm, height=36mm, xmin=-35, xmax=120, ymin=0, ymax=3.9, {ticks}, ytick={{0,1,2,3}}, xlabel={{ساعتی که تأخیر در آن رخ می‌دهد}}, ylabel={{نوبت ازدست‌رفته}}]",
           r"\addplot[draw=c5, fill=c5!18, line width=1.2pt] coordinates {" + stair([(-35, x["before"]), (-b, x["beam"]), (d.FILLED, x["tests"]), (d.DOOR, x["road"])], 120) + r"} \closedcycle;",
           *[ln % (0, 3.9) for ln in lines], r"\end{axis}", r"\end{tikzpicture}}"]
    put("ch61-ds10-day.tex", out)


def delay():
    s = t.steps()
    v = d.shares(d.BASE)[1]
    one = []
    for i in range(1201):
        n = len(v) - d.served(v, d.factor(i / 10) * sum(v))
        if not one or one[-1][1] != n:
            one.append((i / 10, n))
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth, font=\small]",
           r"\begin{axis}[bookplot, width=124mm, height=58mm, xmin=0, xmax=120, ymin=0, ymax=8.6, xtick={0,10,30,60,90,120}, ytick={0,...,8}, xlabel={طول تأخیر (دقیقه)}, ylabel={نوبت ازدست‌رفته}, legend style={at={(0.5,-0.33)}, anchor=north, legend columns=1}]",
           rf"\fill[c3!14] (axis cs:{s[3][0]:.1f},0) rectangle (axis cs:{s[4][0]:.1f},8.6);",
           r"\addplot[draw=c5, line width=1.5pt] coordinates {" + stair([(a, y) for a, _, y in s], 120) + "};", r"\addlegendentry{تأخیر پس از پر شدن ویال‌ها، پیش از خروج}",
           r"\addplot[draw=c1, line width=1.5pt, densely dashed] coordinates {" + stair([(a, z) for a, z, _ in s], 120) + "};", r"\addlegendentry{تأخیر پیش از پر شدن ویال‌ها}",
           r"\addplot[draw=c2, line width=1.2pt, dash pattern=on 1pt off 2pt] coordinates {" + stair(one, 120) + "};", r"\addlegendentry{تأخیر در راه، فقط خودرو ب}",
           rf"\node[anchor=south, text=cInk, font=\footnotesize] at (axis cs:{(s[3][0] + s[4][0]) / 2:.1f},7.7) {{هر دو خط: سه نوبت}};", r"\end{axis}", r"\end{tikzpicture}}"]
    put("ch61-ds10-delay.tex", out)


if __name__ == "__main__":
    day()
    delay()
