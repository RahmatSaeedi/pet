r"""DS-XI figures: writes diagrams/ch69-ds11-line.tex, diagrams/ch69-ds11-days.tex and diagrams/data/ch69-ds11-days.csv."""
import json
import os

from homayoun.report import ROOT

O = json.load(open(os.path.join(ROOT, "companion", "ch69", "expected", "ds11_plan.json"), encoding="utf-8"))
D, M = O["date"], O["money"]
NL = chr(10)


def put(name, lines):
    with open(os.path.join(ROOT, "diagrams", name), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(NL.join(["% Written by companion/ch69/ds11_fig.py; do not edit.", r"\input{_preamble}", r"\begin{document}", *lines, r"\end{document}", ""]))


def line():
    """Time line of the answer: what the draft counted, the empty gap, and the stage of tests (mean durations)."""
    s, gap = 0.155, 34.0                       # mm per day; the gap is drawn with a width of its own, not to scale
    a, r, k = D["install"]["mean"], D["ready"]["mean"], O["contract_day"]
    xa, xb, xr, xk = a * s, (a + gap) * s, (r + gap) * s, k * s
    N = r"\node[note, text=cInk, align=center, anchor=%s] at (%.2f,%.2f) {%s};"
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth, x=1mm, y=1mm]",
           rf"\fill[c1!45] (0,0) rectangle ({xa:.2f},7);", rf"\draw[cInk, densely dashed] ({xa:.2f},0) rectangle ({xb:.2f},7);", rf"\fill[c2!45] ({xb:.2f},0) rectangle ({xr:.2f},7);",
           rf"\draw[cInk, line width=0.6pt] ({xk:.2f},-1.5) -- ({xk:.2f},7);", rf"\draw[->, cInk] (0,0) -- ({xr + 27:.2f},0);",
           N % ("center", (xk + xa) / 2, 3.5, "خرید، ساخت و نصب"), N % ("center", (xa + xb) / 2, 3.5, "؟"), N % ("center", (xb + xr) / 2, 3.5, "آزمون‌ها"),
           N % ("north", 0, -2, r"$0$\\آغاز نوشتن\\مشخصات"), N % ("north", xk, -2, rf"${k:.0f}$\\قرارداد\\(در برنامه)"), N % ("north", xa - 3, -2, rf"${a:.0f}$\\پایان نصب"),
           N % ("north", xr, -2, rf"${r:.0f}$\\آماده، اگر «؟»\\صفر باشد"), N % ("west", xr + 2, 4.5, r"احراز صلاحیت،\\مجوز، آغاز بالینی"),
           rf"\draw[decorate, decoration={{brace, amplitude=1.6mm}}, c1] (0,8.5) -- ({xa:.2f},8.5);", rf"\node[note, text=c1, anchor=south] at ({xa / 2:.2f},10.5) {{پیش‌نویس فقط این مدت را شمرده بود}};",
           rf"\draw[decorate, decoration={{brace, amplitude=1.6mm}}, c2] ({xb:.2f},8.5) -- ({xr:.2f},8.5);", rf"\node[note, text=c2, anchor=south] at ({(xb + xr) / 2:.2f},10.5) {{جاافتاده: آزمون‌ها، ${r - a:.0f}$ روز}};",
           r"\end{tikzpicture}}"]
    put("ch69-ds11-line.tex", out)


def days():
    c = O["curves"]
    with open(os.path.join(ROOT, "diagrams", "data", "ch69-ds11-days.csv"), "w", encoding="utf-8", newline=NL) as fh:
        fh.write("t,install,ready" + NL + "".join(f"{t:.0f},{a:.3f},{b:.3f}{NL}" for t, a, b in zip(c["t"], c["install"], c["ready"]) if 330 <= t <= 800))
    a, b = O["day80"], D["ready"]["p80"]
    put("ch69-ds11-days.tex", [r"\babelsublr{\begin{tikzpicture}[>=Stealth]", r"\begin{axis}[bookplot, width=122mm, height=52mm, xmin=330, xmax=800, ymin=0, ymax=13, xlabel={روز، از آغاز نوشتن مشخصات}, ylabel={درصد تکرارها در هر $10$ روز}]",
        r"\addplot[s1] table[col sep=comma, x=t, y=install] {data/ch69-ds11-days.csv};", r"\addplot[s2] table[col sep=comma, x=t, y=ready] {data/ch69-ds11-days.csv};",
        rf"\draw[cInk, densely dashed] (axis cs:{a:.1f},0) -- (axis cs:{a:.1f},11.2);", rf"\draw[cInk, densely dashed] (axis cs:{b:.1f},0) -- (axis cs:{b:.1f},11.2);",
        rf"\node[note, text=cInk, anchor=south] at (axis cs:{a:.1f},11.2) {{روز ${a:.0f}$}};", rf"\node[note, text=cInk, anchor=south] at (axis cs:{b:.1f},11.2) {{روز ${b:.0f}$}};",
        r"\node[note, text=c1, anchor=east] at (axis cs:418,8.6) {پایان نصب};", r"\node[note, text=c2, anchor=west] at (axis cs:642,6.6) {پذیرفته شدن آخرین آزمون};", r"\end{axis}", r"\end{tikzpicture}}"])


if __name__ == "__main__":
    line()
    days()
    print("DS-XI figures written")
