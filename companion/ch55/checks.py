"""Agreements of Chapter 55: two routes for one number, and what differs between them.
Writes expected/checks.json (lesson values and rows), read by handover and gen_tables."""
import json
import math
import os

import numpy as np

import common as c
import lessons
import model as m
import puzzle

D, H, YR = c.DAY, c.HOUR, c.YR


def rows(V):
    out = []

    def put(name, a, b, label, differ, se=None, n=None):
        out.append({"name": name, "a": float(a), "b": float(b), "label": label, "differ": differ, "se": se, "n": n})

    TF = c.T("F-18")
    S, Tf = V["tank_S"], 7 * D
    num = m.tank_activity_filling_numeric(S, TF, Tf, 20000)
    put(r"فعالیت مخزن در لحظه بستن (مگابکرل)", V["tank_Au"] / 1e6, num / 1e6, "سازگاری", r"رابطه بسته در برابر $20\,000$ گام زمانی؛ هر گام از رابطه دقیق آمده است، پس این سطر فقط درستی جمع گام‌ها را می‌سنجد")
    X = c.MIX
    conc = {"F-18": X["F18_Bq_g"], "Co-58": X["Co58_Bq_g"], "Co-57": X["Co57_Bq_g"]}
    Ts = {k: c.T(k) for k in conc}
    t = 0.0
    while sum(conc[k] * m.factor(Ts[k], t) for k in conc) > c.L1:
        t += 60.0
    put(r"زمان مخلوط سه نوکلئیدی (روز)", V["mix_d"], t / D, "همان مدل، دقیق در برابر عددی", r"نصف کردن پی‌درپی بازه در برابر قدم زدن دقیقه به دقیقه")
    s = V["bud"]["generators"]
    dt = 9 * YR / 12                               # two generators in 18 months: one every nine months
    n = int(round(10 * YR / dt))
    disc = sum(V["gen_A"] * m.factor(c.T("Ge-68"), 10 * YR - (i + 1) * dt) for i in range(13))
    put(r"ژرمانیم ۶۸ انبار پس از ده سال (مگابکرل)", s["A"] / 1e6, disc / 1e6, "همان مدل، دقیق در برابر تقریبی", r"ورود پیوسته در برابر سیزده ژنراتور جدا، هر $9$ ماه یکی؛ آخری سه ماه پیش از شمارش رسیده است")
    put(r"کسر مانده ژرمانیم ۶۸ پس از $18$ ماه", m.factor(c.T("Ge-68"), 18 * YR / 12), 0.27 / 1.11, "سازگاری", r"نیمه‌عمر ارزیابی‌شده در برابر دو عدد برچسب سازنده برای گالیم شویش‌شده؛ عدد دوم برچسب شاید با همان نیمه‌عمر حساب شده باشد")
    f1 = V["foil_one"]
    put(r"ورقه‌ها، میانگین سال پس از ورود دهمی (مگابکرل)", (V["bud"]["foil Co-58"]["A"] + V["bud"]["foil Co-57"]["A"]) / 1e6,
        (f1["Co-58"]["mean"] + f1["Co-57"]["mean"]) / 1e6, "همان مدل، دقیق در برابر عددی", r"ورود پیوسته در برابر ده ورقه جدا و میانگین عددی یک سال")
    sd, f, se, nn = V["mc"]
    put(r"انحراف معیار زمان انتظار فلوئور ۱۸ (ساعت)", f, sd, "همان مدل، دقیق در برابر عددی", r"رابطه $\sigma T/\ln 2$ در برابر نمونه‌گیری", se, nn)
    rng = np.random.default_rng(551)
    N, R, Ht, d = 200000, c.DRUM["radius_m"], 0.17 / (math.pi * c.DRUM["radius_m"] ** 2), 0.5
    r_ = R * np.sqrt(rng.random(N))
    p = 2 * math.pi * rng.random(N)
    z = Ht * (rng.random(N) - 0.5)
    w = d * d / ((d - r_ * np.cos(p)) ** 2 + (r_ * np.sin(p)) ** 2 + z * z)
    put(r"بشکه در برابر نقطه، نیم متر از محور", V["geo_0.5"][0], w.mean(), "همان مدل، دقیق در برابر عددی", r"انتگرال روی حجم در برابر نقطه‌های تصادفی", float(w.std(ddof=1) / math.sqrt(N)), N)
    q = V["mc_1"][1]
    put(r"بشکه فشرده در یک متر، فوتون‌های برخوردنکرده", V["geo_1"][2], q[0], "همان مدل، دقیق در برابر عددی", r"انتگرال روی حجم در برابر برنامه فوتون‌های پراکنده، پیش از نخستین برخورد", q[1], c.DRUM["histories"])
    put(r"زمان بشکه «الف» بدون کبالت (نیمه‌عمر)", V["P"]["noco"]["n"], math.log(30000) / math.log(2), "سازگاری", r"جست‌وجوی عددی در برابر لگاریتم؛ هر دو همان قانون واپاشی")
    return out


def main():
    V = lessons.main()
    V["P"] = puzzle.main()
    V["rows"] = rows(V)
    with open(os.path.join(c.ROOT, "companion", "ch55", "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    for q in V["rows"]:
        print(f"{q['a']:.6g}  {q['b']:.6g}  {100 * (q['b'] / q['a'] - 1):+.3f} %", q["se"], q["n"])
    return V


if __name__ == "__main__":
    main()
