"""Chapter 53 validation rows: two routes for each quantity, what differs between
them, and which kind of relation they have (D-928, D-935a). Every input is a
teaching value and no row is graded independent: the two routes always share the
assumptions of the model. Reads expected/valid.json, writes expected/checks.json."""
import json
import math
import os

import numpy as np

import agree as ag
import common as c
import model as m
from homayoun.report import Report

V = c.read_json("companion/ch53/expected/valid.json")
OUT = {}


def add(key, name_fa, a, b, cat, what_fa, se=None, n=None):
    OUT[key] = {"name_fa": name_fa, "route_a": a, "route_b": b, "rel_diff": (a - b) / b, "cat": cat, "what_fa": what_fa}
    if se is not None:
        OUT[key].update(se_abs=se, n=n, sigma=(a - b) / se)


# the puzzle: additive bookkeeping against the product form
full = tuple(ag.CAUSES)
add("shared", "معما: خطای مشترک چهار علت با هم", -sum(ag.SHARE.values()), ag.error(full), "approx",
    "جمع ساده سهم‌ها در برابر ضرب ضریب‌ها؛ جمع ساده جمله‌های ضربی کوچک را حذف می‌کند")
rng = np.random.default_rng(5353)
sg = rng.choice([-1.0, 1.0], size=(400_000, 4)) * np.array(list(ag.SHARE.values()))
f = float((np.abs(sg.sum(1)) > ag.LIMIT).mean())
add("signs", "معما: سهم حالت‌های علامت که از حد می‌گذرند", f, 0.5, "numeric",
    "نمونه‌گیری علامت‌های تصادفی در برابر شمردن شانزده حالت", se=math.sqrt(f * (1 - f) / 4e5), n="4e5")
add("twooothree", "رأی ۲ از ۳ بی‌پاسخ، شمردن هشت حالت با احتمال ۰٫۱",
    3 * 0.1 ** 2 * 0.9 + 0.1 ** 3, m.missed_trip(0.1, 3, 2), "cons", "جمع دستی در برابر تابع دوجمله‌ای برنامه؛ همان رابطه")
add("mean1", "میانگین احتمال خراب بودن یک کانال", V["approx_hidden"], V["exact_hidden"], "approx",
    "نصف بیشینه در برابر انتگرال تابع نمایی؛ اولی بسط مرتبه اول دومی است")
add("mc23", "رأی ۲ از ۳ بی‌پاسخ، با نرخ اغراق‌شده", V["mc_2oo3_sim"], V["mc_2oo3_exact"], "numeric",
    "نمونه‌گیری زمان خرابی در برابر انتگرال میان دو آزمون", se=V["mc_2oo3_se"], n="6e6")
add("spur23", "فرمان بی‌جای رأی ۲ از ۳، با نرخ اغراق‌شده", V["spur_sim_2oo3"], V["spur_ex_2oo3"], "numeric",
    "شبیه‌سازی رویداد به رویداد، هر کدام دویست هزار ساعت، در برابر رابطه بسته", se=V["spur_se_2oo3"], n="300")
add("rss", "احتمال گذشتن خطای کانال از دو انحراف معیار", V["sp_mc_p"], 0.5 * math.erfc(math.sqrt(2.0)), "numeric",
    "نمونه‌گیری جمع هفت خطای نرمال در برابر دنباله توزیع نرمال", se=V["sp_mc_se"], n="2e7")
d = 2
r_ = m.loop_spectral_radius(m.loop_critical_gain(d), d)
add("loop", "اندازه بزرگ‌ترین ریشه حلقه در بهره بحرانی، دو گام تأخیر", r_, 1.0, "numeric",
    "ریشه عددی معادله حلقه در برابر رابطه سینوسی که از همان معادله آمده است")
add("free", "احتمال ندیدن خرابی در ۲۹۹۵ نیاز", V["sw_frac0"], (1 - 1e-3) ** 2995, "numeric",
    "نمونه‌گیری در برابر توان", se=V["sw_se0"], n="4e5")
add("el", "خرابی هم‌زمان دو برنامه", V["sw_joint_mc"], V["sw_joint"], "numeric",
    "نمونه‌گیری نیازها در برابر میانگین مربع تابع دشواری", se=V["sw_joint_se"], n="2e8")
add("balance", "کمبود ترازنامه برای خطای دو دقیقه‌ای دز چهارم", V["ds_shortfall"], V["ds_expect"], "cons",
    "جمع شش دز در برابر سهم ضرب در خطا؛ همان ضریب واپاشی")
add("wilks", "اندازه نمونه بی‌ایراد، این فصل و فصل ۳۷", V["gov_n"], V["gov_wilks"], "cons",
    "دو فصل همان نامساوی را با همان دو عدد به کار می‌برند")

with open(os.path.join(c.HERE, "expected", "checks.json"), "w", encoding="utf-8", newline="\n") as fh:
    json.dump(OUT, fh, ensure_ascii=False, indent=1)
    fh.write("\n")
r = Report()
for k, v in OUT.items():
    r.line(f"{k:12s} {v['cat']:8s} {v['route_a']:<13.6g} {v['route_b']:<13.6g} {v['rel_diff']:+.1e}"
           + (f"  {v['sigma']:+.2f} se" if "sigma" in v else ""))
r.save(c.out("checks"))
