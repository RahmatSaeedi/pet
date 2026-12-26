r"""Writes the TikZ figures of Chapter 73 (diagrams/ch73-*.tex) with their computed data inline.  Raw strings only."""
import math
import os

import numpy as np

import common as c
import l_number as ln
import l_puzzle as z
import l_supply as ls
import model as m
from homayoun.report import ROOT

HEAD = "\\input{_preamble}\n\\begin{document}\n\\babelsublr{\\begin{tikzpicture}[>=Stealth, font=\\footnotesize]\n"
TAIL = "\\end{tikzpicture}}\n\\end{document}\n"
BOX = r"legend image code/.code={\draw[#1] (0,-0.8mm) rectangle (4mm,0.8mm);}"


def fig(name, title, body):
    with open(os.path.join(ROOT, "diagrams", f"ch73-{name}.tex"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"% Chapter 73: {title} (written by companion/ch73/figdata.py)\n" + HEAD + body.strip("\n") + "\n" + TAIL)


def pts(xy, f="{:.3f}"):
    return " ".join("(" + "{:g}".format(x) + "," + f.format(y) + ")" for x, y in xy)


r = z.region()
fig("puzzle", "both groups rise, the region falls", r"""
  \begin{axis}[bookplot, width=120mm, height=70mm, ybar, bar width=10mm, xmin=0.4, xmax=3.6, ymin=0, ymax=100, xtick={1,2,3}, xticklabels={شهر,روستاها,منطقه}, tick label style={font=\small, text=cInk}, ylabel={اسکن‌شده ظرف دو هفته (درصد)}, """ + BOX + r""", nodes near coords, every node near coord/.append style={font=\small, text=cInk}]
    \addplot[draw=cInkB, fill=cRule] coordinates {(1,80) (2,40) (3,76)};
    \addplot[draw=c1, fill=c1!45] coordinates {(1,85) (2,50) (3,71)};
    \legend{سال پیش از گشایش,سال پس از گشایش}
  \end{axis}
""")

fig("time", "what has to be written down before the opening", r"""
  \tikzset{st/.style={blk, minimum width=33mm, text width=31mm, minimum height=13mm, font=\footnotesize, inner sep=1mm}}
  \draw[flow, line width=1.1pt] (13.2,0) -- (-1.2,0);
  \foreach \x/\t in {11.2/امروز: روی کاغذ, 5.8/روز گشایش, 0.8/یک سال بعد} {\fill[cInk] (\x,0) circle (0.9mm); \node[text=cInk, anchor=south, font=\small] at (\x,0.15) {\t};}
  \node[st, draw=c1, fill=c1!9] at (11.2,-1.4) {پرسش، پایه، منطقه مقایسه و قاعده تصمیم};
  \node[st, draw=c3, fill=c3!10] at (7.75,-3.0) {ثبت برای هر ارجاع، از پیش از گشایش};
  \node[st, draw=c4, fill=c4!8] at (3.4,-1.4) {ادامه همان ثبت با همان تعریف‌ها};
  \node[st, draw=c2, fill=c2!9] at (0.3,-3.0) {حساب، با همان قاعده};
  \draw[boundary] (5.8,-0.2) -- (5.8,-3.9);
  \node[note, anchor=north] at (5.8,-4.0) {آنچه پیش از روز گشایش ثبت نشده باشد، بعداً به دست نمی‌آید};
""")

cols = [("blkA", "c1", "چه جمله‌ای\\\\می‌توان نوشت؟", ["نردبان شواهد", "پایه یک سهم"], []),
        ("blkB", "c2", "پردیس چه\\\\کرد؟", ["نیاز و ظرفیت", "روزهای بی‌محصول", "علت لغو نوبت‌ها"], ["برد تحویل"]),
        ("blkC", "c3", "مردم چه\\\\دریافت کردند؟", ["میانگین انتظار", "زنجیره ارجاع", "میانگین منطقه"], ["ضریب جینی"]),
        ("blkD", "c4", "چه چیزی\\\\تغییر کرد؟", ["تعداد رکوردها", "منطقه مقایسه"], ["پله در سری زمانی"]),
        ("blkWarn", "c5", "پیش از\\\\گشایش", ["برنامه ثبت"], ["خانه‌های کم‌شمار جدول"])]
b = r"  \tikzset{lesson/.style={blk, minimum width=25mm, text width=23mm, minimum height=9mm, font=\footnotesize, inner sep=1mm}, extra/.style={lesson, fill=white, dash pattern=on 3pt off 2pt}}" + "\n"
for i, (st, col, h, main, ex) in enumerate(cols):
    x = 12.0 - 3.0 * i
    b += rf"  \node[{st}, minimum width=25mm, text width=23mm, minimum height=11mm, font=\footnotesize] (h{i}) at ({x:g},0) {{{h}}};" + "\n"
    prev = f"h{i}"
    for j, t in enumerate(main + ex):
        s = "lesson" if j < len(main) else "extra"
        b += rf"  \node[{s}, draw={col}] (l{i}{j}) at ({x:g},{-1.6 - 1.2 * j:g}) {{{t}}};" + "\n"
        b += rf"  \draw[{'flow, draw=cInkB' if j == 0 else 'cInkB, line width=0.5pt'}] ({prev}) -- (l{i}{j});" + "\n"
        prev = f"l{i}{j}"
b += r"  \foreach \u/\v in {h0/h1,h1/h2,h2/h3,h3/h4} \draw[flow, draw=cInkB] (\u) -- (\v);" + "\n"
b += r"  \node[note] at (11.0,-6.3) {کادر خط‌چین: درس تکمیلی};"
fig("map", "map; supplementary lessons in dashed boxes", b)

steps = [("سطح ۱: طرح چه چیزی را ممکن می‌کند؟", "نقشه و حساب", "c1"), ("سطح ۲: پردیس چه کرد؟", "ثبت روزانه پردیس", "c1"),
         ("سطح ۳: مردم چه خدمتی دریافت کردند؟", "ثبت هر ارجاع، تا آخر", "c1"), ("سطح ۴: آیا پردیس علت تغییر منطقه است؟", "منطقه مقایسه و چند فرض", "c2"),
         ("سطح ۵: آیا سلامت مردم بهتر شد؟", "پژوهش بالینی، بیرون از این کتاب", "c5")]
b = ""
for i, (t, need, col) in enumerate(steps):
    y, x1 = 1.25 * i, 13.2
    x0 = 1.6 * i
    b += rf"  \draw[draw={col}, fill={col}!12, line width=0.7pt] ({x0:g},{y:g}) rectangle ({x1:g},{y + 1.13:g});" + "\n"
    b += rf"  \node[anchor=east, text=cInk, font=\small] at ({x1 - 0.15:g},{y + 0.77:g}) {{{t}}};" + "\n"
    b += rf"  \node[anchor=east, text=cInkB] at ({x1 - 0.15:g},{y + 0.32:g}) {{لازم دارد: {need}}};" + "\n"
fig("ladder", "five steps of evidence and what each needs", b)

M = c.CH["month"]
b = ""
for i, (k, t) in enumerate((("came", "کسانی که آمدند"), ("booked", "کسانی که نوبت گرفتند"), ("referred", "همه ارجاع‌شده‌ها"))):
    y, s = -1.3 * i, 0.021
    n, g = M[k], M["examined"]
    b += rf"  \draw[draw=cInkB, fill=white] ({8.6 - n * s:.3f},{y:g}) rectangle (8.6,{y + 0.75:g});" + "\n"
    b += rf"  \draw[draw=c1, fill=c1!35] ({8.6 - g * s:.3f},{y:g}) rectangle (8.6,{y + 0.75:g});" + "\n"
    b += rf"  \node[text=cInk] at ({8.6 - g * s / 2:.3f},{y + 0.37:g}) {{${g}$ اسکن}};" + "\n"
    b += rf"  \node[anchor=west, text=cInk] at (8.75,{y + 0.37:g}) {{{t}: ${n}$}};" + "\n"
    b += rf"  \node[anchor=east, text=cInk, font=\small] at ({8.6 - n * s - 0.1:.3f},{y + 0.37:g}) {{${100 * g / n:.0f}$ درصد}};" + "\n"
fig("bases", "one count over three bases", b)

D, C, Q = ls.demand_medians(), ls.cap_real(), ls.need_total()
fig("cap", "demand meets the capacity in year five", rf"""
  \begin{{axis}}[bookplot, height=70mm, xmin=0.5, xmax=10.6, ymin=0, ymax=6200, xtick={{1,...,10}}, ytick={{0,2000,4000,6000}}, xlabel={{سال پس از گشایش}}, ylabel={{اسکن در سال}}]
    \addplot[s1, mark=*, mark size=1.5pt] coordinates {{{pts([(y, D[y]) for y in sorted(D)], "{:.0f}")}}};
    \draw[s2] (axis cs:0.5,{C:.0f}) -- (axis cs:10.4,{C:.0f});
    \draw[sLimit] (axis cs:0.5,{Q:.0f}) -- (axis cs:10.4,{Q:.0f});
    \node[anchor=south, text=cInk] at (axis cs:2.3,{Q:.0f}) {{نیاز امروز، $5014$}};
    \node[anchor=north, text=cInk] at (axis cs:8.4,{C - 60:.0f}) {{ظرفیت دو اسکنر، $4197$}};
    \node[anchor=west, text=cInk] at (axis cs:3.2,2500) {{تقاضا (میانه)}};
  \end{{axis}}
""")

t3, t5 = ls.reach(3)[0], ls.reach(5)[0]
fig("reach", "minutes of road against the two limits", rf"""
  \begin{{axis}}[bookplot, xbar, bar width=6mm, width=112mm, height=58mm, xmin=0, xmax=180, ymin=0.4, ymax=3.6, ytick={{1,2,3}}, yticklabels={{}}, ymajorgrids=false, xmajorgrids=true, xlabel={{زمان راه (دقیقه)}}]
    \addplot[draw=c1, fill=c1!25] coordinates {{(40,3) (90,2) (160,1)}};
    \draw[c2, line width=1.1pt, dash pattern=on 6pt off 2.5pt] (axis cs:{t3:.1f},0.4) -- (axis cs:{t3:.1f},3.75);
    \draw[c5, line width=1.1pt, dash pattern=on 3pt off 2pt] (axis cs:{t5:.1f},0.4) -- (axis cs:{t5:.1f},3.75);
    \node[anchor=south, text=cInk] at (axis cs:{t3:.1f},3.75) {{سقف سه برابر}}; \node[anchor=south, text=cInk] at (axis cs:{t5:.1f},3.75) {{سقف پنج برابر}};
    \node[anchor=east, text=cInk] at (axis cs:-3,3) {{بیمارستان الف، $30$ کیلومتر}}; \node[anchor=east, text=cInk] at (axis cs:-3,2) {{بیمارستان ب، $100$ کیلومتر}}; \node[anchor=east, text=cInk] at (axis cs:-3,1) {{بیمارستان ج، $200$ کیلومتر}};
  \end{{axis}}
""")

s = ls.spells()
day = [1 - (1 - s["u"]) ** 250] + [1 - math.exp(-250 * s["a"] * s["u"] ** k) for k in (2, 3)]
ren = [1 - math.exp(-s["n_ren"] * math.exp(-k / s["mttr"])) for k in (1, 2, 3)]
fig("spells", "chance that a year has an outage of at least k days", rf"""
  \begin{{axis}}[bookplot, height=66mm, ybar, bar width=11mm, xmin=0.4, xmax=3.6, ymin=0, ymax=1.12, xtick={{1,2,3}}, ytick={{0,0.5,1}}, xlabel={{طول توقف: دست‌کم این تعداد روز}}, ylabel={{احتمال چنین توقفی در یک سال}}, {BOX}, legend style={{at={{(0.5,-0.27)}}}}, nodes near coords, every node near coord/.append style={{font=\footnotesize, text=cInk, /pgf/number format/fixed, /pgf/number format/precision=3}}]
    \addplot[draw=c1, fill=c1!45] coordinates {{{pts(zip(range(1, 4), day))}}};
    \addplot[draw=c2, fill=c2!45] coordinates {{{pts(zip(range(1, 4), ren))}}};
    \legend{{روزهای مستقل,خرابی و تعمیر}}
  \end{{axis}}
""")

b = ""
for i, (y, t) in enumerate((("year_1", "سال اول"), ("year_2", "سال دوم"))):
    q, yy, x = c.CA[y], -1.5 * i, 10.0
    for k, col, lab in (("product", "c1", "فقط نبود محصول"), ("both", "c4", "هر دو"), ("scanner", "c2", "فقط اسکنر")):
        w = q[k] * 0.05
        b += rf"  \draw[draw={col}, fill={col}!30] ({x - w:.2f},{yy:g}) rectangle ({x:.2f},{yy + 0.8:g});" + "\n"
        b += rf"  \node[text=cInk] at ({x - w / 2:.2f},{yy + 0.4:g}) {{${q[k]}$}};" + "\n"
        if i == 0:
            b += rf"  \node[text=cInkB, anchor=south] at ({x - w / 2:.2f},{yy + 0.85:g}) {{{lab}}};" + "\n"
        x -= w
    b += rf"  \node[anchor=west, text=cInk] at (10.15,{yy + 0.4:g}) {{{t}: $200$ نوبت}};" + "\n"
fig("cancel", "same total, other causes", b)

b = r"  \begin{axis}[bookplot, width=120mm, height=64mm, xmin=0, xmax=60, ymin=0.3, ymax=3.6, ytick={1,2.5}, yticklabels={}, ymajorgrids=false, xmajorgrids=true, xlabel={انتظار (روز)}]" + "\n"
for y0, xs, col in ((2.5, c.RE["waits_before"], "cInkB"), (1.0, c.RE["waits_after"], "c1")):
    seen = {}
    for x in xs:
        k = seen[x] = seen.get(x, 0) + 1
        b += rf"    \fill[{col}] (axis cs:{x},{y0 + 0.17 * (k - 1):.2f}) circle (1.1mm);" + "\n"
for k in range(3):
    b += rf"    \draw[c5, line width=1pt, -{{Stealth}}] (axis cs:40,{1 + 0.2 * k:.2f}) -- (axis cs:47,{1 + 0.2 * k:.2f}); \draw[c5, fill=white, line width=0.8pt] (axis cs:40,{1 + 0.2 * k:.2f}) circle (1.1mm);" + "\n"
b += r"""    \draw[sInk] (axis cs:14,2.25) -- (axis cs:14,3.0); \node[anchor=south, text=cInk] at (axis cs:15.5,3.0) {میانگین $14$};
    \draw[sInk] (axis cs:11,0.75) -- (axis cs:11,1.75); \node[anchor=south, text=cInk] at (axis cs:12,1.75) {میانگین $11$};
    \node[anchor=east, text=cInk] at (axis cs:-1,2.5) {پیش از تغییر}; \node[anchor=east, text=cInk] at (axis cs:-1,1.0) {پس از تغییر};
    \node[anchor=south, text=cInk] at (axis cs:46,1.5) {هنوز منتظر}; \node[anchor=south, text=cInk] at (axis cs:54,2.6) {یک نفر، $54$};
  \end{axis}"""
fig("queue", "ten waits before and after, and three people still waiting", b)

fig("bounds", "bounds of the share that reached a report", r"""
  \begin{axis}[bookplot, width=112mm, height=52mm, xmin=70, xmax=92, ymin=0.4, ymax=2.6, ytick={1,2}, yticklabels={}, ymajorgrids=false, xmajorgrids=true, xtick={70,75,80,85,90}, xlabel={گزارش‌های رسیده از هر صد ارجاع}]
    \draw[c1, line width=5pt] (axis cs:76.2,2) -- (axis cs:88.2,2); \draw[c2, line width=5pt] (axis cs:79,1) -- (axis cs:84,1);
    \fill[cInk] (axis cs:86.6,2) circle (1.1mm); \fill[cInk] (axis cs:83.2,1) circle (1.1mm);
    \node[anchor=south, text=cInk] at (axis cs:82.2,2.1) {$76.2$ تا $88.2$}; \node[anchor=south, text=cInk] at (axis cs:81.5,1.1) {$79$ تا $84$};
    \node[anchor=east, text=cInk] at (axis cs:69.6,2) {سال اول}; \node[anchor=east, text=cInk] at (axis cs:69.6,1) {سال دوم};
  \end{axis}
""")

o = c.RO
S0, S1 = m.mix(o["before"], .2), m.mix(o["after"], .6)
fig("mix", "the mean of two roads against the far fraction", rf"""
  \begin{{axis}}[bookplot, height=70mm, xmin=0, xmax=1, ymin=0.65, ymax=1.0, xtick={{0,0.2,0.4,0.6,0.8,1}}, ytick={{0.7,0.8,0.9,1.0}}, xlabel={{سهم محموله‌های راه دور}}, ylabel={{سهم محموله‌های به‌موقع}}]
    \addplot[sInk, dash pattern=on 6pt off 2.5pt, forget plot] coordinates {{(0,0.95) (1,0.70)}};
    \addplot[s1] coordinates {{(0,0.97) (1,0.76)}};
    \draw[sLimit] (axis cs:0,{S0:.3f}) -- (axis cs:0.62,{S0:.3f}); \draw[sLimit] (axis cs:0.3333,0.65) -- (axis cs:0.3333,{S0:.3f});
    \fill[cInk] (axis cs:0.2,{S0:.3f}) circle (1.2mm); \fill[c1] (axis cs:0.6,{S1:.3f}) circle (1.2mm);
    \draw[flow, draw=c2] (axis cs:0.215,{S0 - 0.003:.3f}) -- (axis cs:0.585,{S1 + 0.004:.3f});
    \node[anchor=north, text=cInk] at (axis cs:0.13,0.89) {{سال اول، $0.90$}}; \node[anchor=south west, text=cInk] at (axis cs:0.6,{S1 + 0.005:.3f}) {{سال دوم، $0.844$}};
    \node[anchor=west, text=cInk] at (axis cs:0.345,0.67) {{مرز، $0.33$}};
    \node[anchor=west, text=cInk] at (axis cs:1.01,0.76) {{سال دوم}}; \node[anchor=west, text=cInk] at (axis cs:1.01,0.70) {{سال اول}};
  \end{{axis}}
""")


def power(n, a=.08, b=.06):
    pb = (a + b) / 2
    return m.Phi((abs(a - b) - 1.96 * math.sqrt(2 * pb * (1 - pb) / n)) / math.sqrt((a * (1 - a) + b * (1 - b)) / n)) + \
        m.Phi((-abs(a - b) - 1.96 * math.sqrt(2 * pb * (1 - pb) / n)) / math.sqrt((a * (1 - a) + b * (1 - b)) / n))


fig("number", "chance of seeing a real fall from 8 to 6 per cent", rf"""
  \begin{{axis}}[bookplot, height=66mm, xmin=0, xmax=5000, ymin=0, ymax=1.05, xtick={{0,1000,2000,3000,4000,5000}}, ytick={{0,0.2,0.4,0.6,0.8,1}}, xlabel={{تعداد نوبت در هر دوره}}, ylabel={{احتمال دیدن کاهش واقعی}}]
    \addplot[s1] coordinates {{{pts([(n, power(n)) for n in [60, 100, 200, 300, 500, 750] + list(range(1000, 5001, 250))])}}};
    \draw[sLimit] (axis cs:0,0.8) -- (axis cs:2554,0.8) -- (axis cs:2554,0);
    \fill[c2] (axis cs:100,{power(100):.3f}) circle (1.1mm); \node[anchor=west, text=cInk] at (axis cs:190,0.06) {{$100$ نوبت}};
    \node[anchor=west, text=cInk] at (axis cs:2600,0.1) {{$2554$ نوبت}};
  \end{{axis}}
""")

fig("did", "two regions over three years", r"""
  \begin{axis}[bookplot, height=70mm, xmin=0.8, xmax=3.6, ymin=10, ymax=17, xtick={1,2,3}, xticklabels={دو سال پیش از گشایش,سال پیش از گشایش,سال پس از گشایش}, tick label style={font=\footnotesize, text=cInk}, ylabel={میانگین انتظار (روز)}]
    \addplot[s2, mark=square*, mark size=1.7pt, mark options={solid}] coordinates {(1,16) (2,15) (3,14)};
    \addplot[s1, mark=*, mark size=1.9pt] coordinates {(1,16) (2,14) (3,11.5)};
    \addplot[sLimit] coordinates {(2,14) (3,13)}; \addplot[s4] coordinates {(2,14) (3,12)};
    \node[anchor=west, text=cInk] at (axis cs:3.03,14) {مقایسه، $14$}; \node[anchor=west, text=cInk] at (axis cs:3.03,11.5) {پردیس، $11.5$};
    \node[anchor=west, text=cInk] at (axis cs:3.03,13) {با روند منطقه مقایسه، $13$}; \node[anchor=west, text=cInk] at (axis cs:3.03,12.15) {با روند خود منطقه، $12$};
  \end{axis}
""")

W = c.ITS
y = ln.series(np.random.default_rng(W["seed"]))
f = m.its_fit(y, W["t0"])
B = f["b"]
fig("its", "one invented series with a known step of minus three", rf"""
  \begin{{axis}}[bookplot, height=70mm, xmin=0, xmax=49, ymin=8, ymax=18, xtick={{0,12,24,36,48}}, xlabel={{ماه}}, ylabel={{میانگین انتظار ماه (روز)}}]
    \addplot[only marks, mark=*, mark size=1.2pt, color=cInkB] coordinates {{{pts([(i + 1, v) for i, v in enumerate(y)], "{:.2f}")}}};
    \addplot[s1] coordinates {{(1,{B[0]:.2f}) (24.5,{B[0] + 23.5 * B[1]:.2f})}}; \addplot[s1, forget plot] coordinates {{(24.5,{B[0] + B[2] + 23.5 * B[1] - .5 * B[3]:.2f}) (48,{B[0] + B[2] + 47 * B[1] + 23 * B[3]:.2f})}};
    \addplot[s2] coordinates {{(1,14) (24.5,14.94)}}; \addplot[s2, forget plot] coordinates {{(24.5,11.94) (48,12.88)}};
    \draw[sLimit] (axis cs:24.5,8) -- (axis cs:24.5,17.6); \node[anchor=south, text=cInk] at (axis cs:24.5,17.5) {{گشایش}};
    \legend{{,خط برازش,خط واقعی}}
  \end{{axis}}
""")

q = z.newcomers()
fig("answer", "what the share before could have been for the same 1500 people", r"""
  \begin{axis}[bookplot, width=118mm, height=46mm, xmin=45, xmax=90, ymin=0, ymax=2.2, ytick=\empty, ymajorgrids=false, xmajorgrids=true, xtick={50,60,70,80,90}, xlabel={اسکن‌شده ظرف دو هفته، از همان $1500$ نفر (درصد)}]
    \draw[c3, line width=6pt] (axis cs:50.7,1) -- (axis cs:71,1); \draw[c5, line width=6pt] (axis cs:71,1) -- (axis cs:84,1);
    \draw[sInk] (axis cs:71,0) -- (axis cs:71,1.7); \node[anchor=south, text=cInk, font=\small] at (axis cs:71,1.7) {سال پس از گشایش، $71$};
    \node[anchor=north, text=cInk] at (axis cs:60.8,0.8) {دسترسی بیشتر شده است}; \node[anchor=north, text=cInk] at (axis cs:78.8,0.8) {کمتر شده است};
    \node[anchor=south, text=cInk] at (axis cs:52.5,1.15) {هیچ‌کدام، $50.7$}; \node[anchor=south, text=cInk] at (axis cs:83.5,1.15) {همه، $84$};
  \end{axis}
""")
print("figures written; one series: step", B[2], "se", f["se_ols"][2])
