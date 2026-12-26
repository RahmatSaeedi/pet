r"""Checks of Chapter 70.  Stops if the present numbers of the studios differ from those stored with the reruns, if a rerun and
the chapter's short formulas disagree, or if a number typed in the prose no longer equals the value it stands for."""
import glob
import json
import os
import random

import common as c
import l_chain as lc
import model as m

EXP = os.path.join(c.HERE, "expected")
ROWS = []


def add(fa, two, diff, indep):
    ROWS.append(dict(fa=fa, two=two, diff=diff, indep=indep))


def load(n):
    with open(os.path.join(EXP, n), encoding="utf-8") as fh:
        return json.load(fh)


def stored():
    J, now = load("rerun.json"), c.all_values()
    bad = {k: (J["before"][k], now[k]) for k in now if J["before"][k] != now[k]}
    if bad:
        raise SystemExit(f"numbers of the studios moved since the reruns; run rerun.py again: {bad}")
    if J["activity_all"]["touched"] != [1, 4, 5, 10]:
        raise SystemExit(f"sections touched: {J['activity_all']['touched']}")
    a, z = J["activity_all"]["after"], J["activity_fifteen"]["after"]
    late = {q for q in a if a[q] != z[q]}
    if late != {"campus2", "over58"} or J["activity_fifteen"]["touched"] != [1, 4, 5, 10]:
        raise SystemExit(f"the three late copies moved something else: {late}")
    f = lc.real(J["activity_all"]["factor"])
    tol = dict(eob4=.02, gap4=.03, dose5=.003, bare5y=.01, office5=.001, office5b=.002, lead5=.06, eob10=.03, beam10=.03)
    for k, t in tol.items():
        if abs(a[k] - f[k]) > t:
            raise SystemExit(f"rerun and short formula differ: {k} {a[k]} {f[k]}")
    same = [k for k in c.S if k not in tol and a[k] != now[k]]
    print("moved in the rerun but not in the short formulas:", {k: (now[k], a[k]) for k in same})
    if not set(same) <= {"door4", "overlap6", "bare5", "all5p", "dose5m", "times5", "over58"}:
        raise SystemExit(f"a path the chapter does not name: {same}")
    add("وقت خالی باریکه پس از اصلاح", "اجرای دوباره برنامه‌ها در برابر @eq-ch70-beam", f"${abs(a['gap4'] - f['gap4']):.2f}$ دقیقه (گرد شدن ورودی)", "همان مدل؛ مسیر ازقلم‌افتاده را نشان می‌دهد")
    add("دز سالانه کارشناس پس از اصلاح", "اجرای دوباره در برابر ضرب در $1.1$", "کمتر از رقم آخر چاپ‌شده؛ در اجرای اول ده درصد بود", "همان مدل؛ رونوشت دوازدهم را نشان داد، سه‌تای بعدی را نه")


def beam():
    """Beam time by stepping dN/dt = P - lambda N, against the logarithm."""
    v = c.all_values()
    a, s, lam, n, t, h = v["eob4"], v["sat4"], m.LN2 / c.F18, 0.0, 0.0, 1e-4
    while n < a:
        k1 = lam * (s - n)
        n += h * lam * (s - (n + h / 2 * k1))
        t += h
    ref = m.minutes(a, s, c.F18)
    assert abs(t - ref) < 2 * h, (t, ref)
    add("زمان باریکه برای دسته بیمارستان‌ها", "رابطه لگاریتمی در برابر حساب گام به گام", "کمتر از $0.001$ دقیقه", "همان مدل، دقیق در برابر عددی")


def elastic():
    v = c.all_values()
    x = v["eob4"] / v["sat4"]
    num = m.elasticity(lambda k: m.minutes(x * k, 1, 1))
    assert abs(num - m.minutes_elasticity(x)) < 1e-6
    add("کشسانی زمان باریکه", "@eq-ch70-beamE در برابر تفاوت‌گیری عددی", "کمتر از $10^{-6}$", "همان مدل، دقیق در برابر عددی")
    p = c.A("four_box")
    e = m.elasticity(lambda q: m.chain(p, q)["left"])
    assert abs(e + 480 / 20 * 4 / 20 * 3) < 1e-6
    add("کشسانی آنچه در مخزن می‌ماند", "قاعده ضرب و جمع در برابر حساب دوباره زنجیره", "کمتر از $10^{-6}$", "همان مدل، دقیق در برابر عددی")


def chance(n=100, d=2, runs=20000, seed=70):
    rnd, lo = random.Random(seed), 10 ** (d - 1)
    s = s2 = 0
    for _ in range(runs):
        cnt = {}
        for _ in range(n):
            q = rnd.randrange(lo, 10 * lo)
            cnt[q] = cnt.get(q, 0) + 1
        k = sum(z * (z - 1) // 2 for z in cnt.values())
        s, s2 = s + k, s2 + k * k
    mean = s / runs
    se = ((s2 / runs - mean ** 2) / runs) ** .5
    z = (mean - m.equal_pairs(n, d)) / se
    print(f"equal pairs, n {n}, digits {d}: formula {m.equal_pairs(n, d):.3f}, {runs} runs {mean:.3f} +- {se:.3f}, z {z:+.2f}")
    assert abs(z) < 3.5
    add("جفت‌های یکسان میان صد عدد دورقمی", "@eq-ch70-chance در برابر $20\\,000$ شبیه‌سازی", f"${z:+.1f}$ خطای معیار", "رابطه در برابر شبیه‌سازی همان فرض؛ فرض هم‌احتمال بودن رقم‌ها را نمی‌آزماید")


def gini():
    from reads import pairs
    P = pairs(load("reads.json"))
    x = [sum(1 for a, _ in P if a == k) for k in range(1, 12)]
    assert abs(m.gini(x) - m.gini_sorted(x)) < 1e-12
    add("ضریب جینی خواننده‌ها", "جمع همه جفت‌ها در برابر رابطه عددهای مرتب", "صفر", "دو شکل یک تعریف؛ اشتقاق را می‌آزماید")
    return P


def prose(P):
    """Numbers typed in the lessons, each against the value read by name (all files of the chapter together)."""
    v, a = c.all_values(), load("rerun.json")["activity_all"]["after"]
    text = "".join(open(p, encoding="utf-8").read() for p in sorted(glob.glob(os.path.join(c.ROOT, "chapters", "70", "*.qmd"))) if "-gen-" not in p)
    want = [("need", v["need"], ".0f"), ("fdg", v["fdg"], ".0f"), ("hot_cycle", v["hot_cycle"], ".0f"), ("wall", v["wall"], ".1f"), ("wall_spec", v["wall_spec"], ".1f"),
            ("pcm_day", v["pcm_day"], ".1f"), ("k_low", v["k_low"], ".0f"), ("k_high", v["k_high"], ".0f"), ("gap", v["gap4"], ".2f"), ("eob", v["eob4"], ".2f"),
            ("door", v["door4"], ".2f"), ("chain", v["chain4"], ".4f"), ("sat", v["sat4"], ".1f"), ("beam", 20 - v["gap4"], ".2f"), ("dose", v["dose5"], ".2f"),
            ("bare", v["bare5y"], ".2f"), ("office", v["office5"], ".2f"), ("body", v["office5b"], ".2f"), ("lead", v["lead5"], ".1f"),
            ("claim", v["claim_d"], ".0f"), ("norods", v["no_rods_h"], ".2f"), ("buoy", v["buoy"], ".3f"),
            ("air lo", v["air_short"], ".0f"), ("air hi", v["air_long"], ".0f"), ("install", v["install"], ".0f"), ("ready", v["ready80"], ".0f"),
            ("between", round(v["ready80"]) - round(v["install"]), ".0f"), ("budget", v["budget"], ".1f"), ("eob10", v["eob10"], ".1f"), ("dose m", v["dose5m"], ".2f"),
            ("door new", a["door4"], ".2f"), ("eob new", a["eob4"], ".2f"), ("beam new", 20 - a["gap4"], ".2f"), ("gap new", a["gap4"], ".2f"), ("dose new", a["dose5"], ".2f"),
            ("office new", a["office5"], ".2f"), ("body new", a["office5b"], ".2f"), ("lead new", a["lead5"], ".1f"), ("eob10 new", a["eob10"], ".2f"),
            ("gap shift", v["gap4"] - a["gap4"], ".2f"), ("gap pct", -100 * (a["gap4"] / v["gap4"] - 1), ".0f"),
            ("beam pct", 100 * ((20 - a["gap4"]) / (20 - v["gap4"]) - 1), ".1f"),
            ("need X", c.pick(61, "ds10_day", "sum at the door; at end of bombardment", 0), ".2f")]
    miss = [(k, format(x, s)) for k, x, s in want if format(x, s) not in text]
    if miss:
        raise SystemExit(f"not found in the prose: {miss}")
    print(len(want), "typed numbers of the prose equal the values read by name")


if __name__ == "__main__":
    stored()
    beam()
    elastic()
    chance()
    prose(gini())
    with open(os.path.join(EXP, "checks.json"), "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump({"rows": ROWS}, fh, ensure_ascii=False, indent=1)
    print(len(ROWS), "checks written")
