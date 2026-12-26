r"""DS-IX figures: writes diagrams/ch56-ds9-night.tex and diagrams/ch56-ds9-rooms.tex from the
studio's own functions. diagrams/ch56-ds9-links.tex is drawn by hand."""
import os

import ds9_lib as L
import ds9_night as N
import ds9_turn as T

SRC = "% Written by companion/ch56/ds9_fig.py; do not edit."


def put(name, lines):
    with open(os.path.join(L.ROOT, "diagrams", name), "w", encoding="utf-8", newline=L.NL) as fh:
        fh.write(L.NL.join([SRC, r"\input{_preamble}", r"\begin{document}", *lines, r"\end{document}", ""]))


def night():
    k = N.links()
    rows = [("fan", "چرخش بادزن خروجی"), ("air", "هوای فشرده"), ("battery", "باتری"), ("fuel", "سوخت دیزل"), ("tower", r"آب مدار دوم، اگر\\رآکتور ساخته شود")]
    dry = N.air_cases()[0][1] * 60
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth]",
           r"\begin{axis}[bookplot, width=122mm, height=66mm, xmode=log, xmin=1, xmax=200000, ymin=-0.7, ymax=4.7, y dir=reverse,",
           r"  ymajorgrids=false, xmajorgrids=true, xtick={1,10,60,600,3600,43200}, xminorticks=false,",
           r"  xticklabels={{1 ثانیه},{10 ثانیه},{1 دقیقه},{10 دقیقه},{1 ساعت},{12 ساعت}}, x tick label style={font=\footnotesize, text=cInk},",
           "  ytick={0,...,4}, yticklabels={" + ",".join("{" + n + "}" for _, n in rows) + r"}, yticklabel style={font=\footnotesize, text=cInk, align=right},",
           r"  xlabel={زمان پس از قطع برق (مقیاس لگاریتمی، از ثانیه $1$)}]", r"\addplot[draw=none, forget plot] coordinates {(1,0) (100000,4)};"]
    for y, (i, _) in enumerate(rows):
        a, b = (3600 * x for x in k[i])
        out.append(rf"\fill[c1!55] (axis cs:1,{y - 0.2}) rectangle (axis cs:{a:.4g},{y + 0.2});")
        if i == "air":      # the assumed leak, and up to a loop without a leak
            out.append(rf"\fill[c1!25] (axis cs:{a:.4g},{y - 0.2}) rectangle (axis cs:{dry:.4g},{y + 0.2});")
            a = dry
        if b > a:
            out.append(rf"\draw[draw=c5, fill=c5!12, densely dashed] (axis cs:{a:.4g},{y - 0.2}) rectangle (axis cs:{b:.4g},{y + 0.2});")
        out.append(rf"\draw[draw=cInk, line width=1.6pt] (axis cs:{b:.4g},{y - 0.36}) -- (axis cs:{b:.4g},{y + 0.36});")
    m = (dry * 3600 * k["air"][1]) ** 0.5
    out += [rf"\node[note] at (axis cs:{m:.4g},0.55) {{کسری}};", r"\end{axis}", r"\end{tikzpicture}}"]
    put("ch56-ds9-night.tex", out)


def rooms():
    p = T.rooms()
    st = [("base", r"هر سه بادزن\\کار می‌کنند"), ("exhaust", r"دریچه‌های خروجی\\بسته"), ("supply", r"دریچه ورودی\\بسته"), ("all", r"همه\\بسته")]
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth]",
           r"\begin{axis}[bookplot, width=122mm, height=70mm, ybar, bar width=6mm, xmin=-0.55, xmax=3.55, ymin=-20, ymax=16,",
           r"  xtick={0,1,2,3}, xticklabels={" + ",".join("{" + n + "}" for _, n in st) + r"}, x tick label style={align=center, text=cInk, font=\footnotesize},",
           r"  axis x line=bottom, ylabel={فشار نسبت به بیرون ($\mathrm{Pa}$)}, legend style={at={(0.5,-0.24)}, anchor=north, legend columns=3}]"]
    for j, (n, c, f) in enumerate((("راهرو", "c1", "c1!55"), ("آزمایشگاه", "c3", "c3!55"), ("سلول", "c2", "c2!60"))):
        out.append(rf"\addplot[draw={c}, fill={f}] coordinates {{" + " ".join(f"({x},{abs(p[k][j]) < 1e-6 and 0 or round(p[k][j], 2)})" for x, (k, _) in enumerate(st)) + "};")
        out.append(rf"\addlegendentry{{{n}}}")
    out += [r"\draw[draw=cInkB, line width=0.8pt] ({rel axis cs:0,0}|-{axis cs:0,0}) -- ({rel axis cs:1,0}|-{axis cs:0,0});", r"\end{axis}", r"\end{tikzpicture}}"]
    put("ch56-ds9-rooms.tex", out)


if __name__ == "__main__":
    night()
    rooms()
