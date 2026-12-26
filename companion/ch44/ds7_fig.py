r"""DS-VII figures: writes diagrams/ch44-ds7-front.tex and diagrams/ch44-ds7-stable.tex from the
studio's own functions. The block diagram ch44-ds7-campus.tex is drawn by hand."""
import os

import ds7_cdr as cdr
import ds7_lib as d

SRC = "% Written by companion/ch44/ds7_fig.py; do not edit."
HEAD = [r"\input{_preamble}", r"\begin{document}"]


def put(name, lines):
    with open(os.path.join(d.ROOT, "diagrams", name), "w", encoding="utf-8", newline=d.NL) as fh:
        fh.write(d.NL.join([SRC, *HEAD, *lines, r"\end{document}", ""]))


def front():
    P, J, N = d.zoned()
    L = d.layouts()
    xy = lambda ix, A, B: " ".join(f"({A[i]:.2f},{B[i]:.0f})" for i in ix)  # noqa: E731
    z = [i for _, i in d.price_steps(J, N)]
    rest = [i for i in d.front(J, N) if i not in z]
    al = [i for i in d.front(L["J"], L["N"]) if L["J"][i] < 1000]
    m = L["m"]
    b = (m.travel_cost(L["B"]), m.crossing_counts(m.route_all(L["B"]))[0])
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth]",
           r"\begin{axis}[bookplot, width=122mm, height=78mm, xmin=825, xmax=1005, ymin=36, ymax=72, clip=false,",
           r"  xlabel={هزینه سفر $J$ (واحد هزینه در روز)}, ylabel={امتیاز تقاطع $N_x$},",
           r"  legend style={at={(0.5,-0.24)}, anchor=north, legend columns=2}]",
           r"\addplot[s1, mark=*, mark size=2pt, mark options={solid}] coordinates {" + xy(z, J, N) + "};",
           r"\addplot[only marks, mark=o, mark size=2pt, color=c1] coordinates {" + xy(rest, J, N) + "};",
           r"\addplot[s2, mark=square*, mark size=1.6pt, mark options={solid}] coordinates {" + xy(al, L["J"], L["N"]) + "};",
           rf"\addplot[only marks, mark=triangle*, mark size=3pt, color=c4] coordinates {{({b[0]:.2f},{b[1]:.0f})}};",
           r"\legend{با منطقه‌بندی: برنده با یک قیمت $q$, با منطقه‌بندی: بقیه نقطه‌های جبهه, بدون منطقه‌بندی: جبهه, چیدمان طراح}"]
    side = ["south west", "north east", "south west", "south west", "north west"]
    for k, i in enumerate(z):
        out.append(rf"\node[anchor={side[k]}, font=\footnotesize, text=c1] at (axis cs:{J[i]:.2f},{N[i]:.0f}) {{$Z_{k + 1}$}};")
    out += [r"\end{axis}", r"\end{tikzpicture}}"]
    put("ch44-ds7-front.tex", out)


def stable():
    T = {k[1]: k[4] for k in cdr.turns()}
    # label, interval of change (per cent) in which the choice stays; None = open to the test range
    rows = [("پهنای نیم‌یوغ", T["yoke"], None), ("شتاب زمین خانه یک", None, T["pga"]), ("وزن سیل", T["w_flood"], None),
            ("ارتفاع خانه یک بالای تراز سیل", T["margin"], None), ("فاصله خانه یک تا جاده", None, T["road"]),
            ("جای آزاد در راهرو", T["clearance"], None), ("وزن فاصله تا جاده", None, T["w_access"]),
            ("نسبت زمین به ردپا", T["ratio"], None), ("حد شتاب در شرط حذف", T["limit"], None),
            ("قیمت $q$، برای $Z_5$", T["q"], None),
            ("وزن فاصله تا آب", None, T["w_water"]), ("وزن زمین‌لرزه", None, T["w_seismic"]),
            ("وزن جمعیت", None, None), ("هر ورودی هزینه توسعه", None, None)]
    s = 0.09                                                  # cm per per cent
    out = [r"\babelsublr{\begin{tikzpicture}[>=Stealth]"]
    bot = -0.52 * len(rows) + 0.2
    for x in (-50, -25, 0, 25, 50):
        c, w = ("cInkB", "0.8pt") if x == 0 else ("cGridline", "0.5pt")
        out.append(rf"\draw[draw={c}, line width={w}] ({x * s:.3f},0.35) -- ({x * s:.3f},{bot:.2f});")
        out.append(rf"\node[note, anchor=north] at ({x * s:.3f},{bot:.2f}) {{${x:+d}$}};" if x else rf"\node[note, anchor=north] at (0,{bot:.2f}) {{$0$}};")
    for k, (nm, lo, hi) in enumerate(rows):
        y = -0.52 * k
        a, b = (-50 if lo is None else 100 * lo), (50 if hi is None else 100 * hi)
        out.append(rf"\draw[draw=c1!45, line width=4.5pt] ({a * s:.3f},{y:.2f}) -- ({b * s:.3f},{y:.2f});")
        for v, e in ((lo, a), (hi, b)):
            if v is not None:
                out.append(rf"\fill[c5] ({e * s:.3f},{y:.2f}) circle (2.2pt);")
                out.append(rf"\node[note, anchor={'east' if e < 0 else 'west'}, xshift={'-' if e < 0 else ''}2pt, fill=white, inner sep=1pt] at ({e * s:.3f},{y:.2f}) {{${e:+.0f}$}};")
        out.append(rf"\node[anchor=west, font=\footnotesize, text=cInk] at ({50 * s + 0.15:.2f},{y:.2f}) {{{nm}}};")
    out.append(rf"\node[note, anchor=north] at (0,{bot - 0.42:.2f}) {{تغییر ورودی (درصد مقدار امروز)}};")
    out.append(r"\end{tikzpicture}}")
    put("ch44-ds7-stable.tex", out)


if __name__ == "__main__":
    front()
    stable()
