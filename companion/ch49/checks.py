r"""Chapter 49 validation rows.  Each row says what DIFFERS between the two routes, and its
independence category: independent, measured, published, consistency, re-run, or 'same model,
one route exact and the other an approximation of it'.  diff is a - b for temperatures (unit K)
and a/b - 1 otherwise."""
from __future__ import annotations

import contextlib
import io
import json
import os

import common as c
import s49_a
import s49_c
import s49_d
import s49_f
import s49_g

JSON = os.path.join(c.ROOT, "companion", "ch49", "expected", "valid.json")
EXACT = "same model, one route exact and the other an approximation of it"


def _q(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


def rows():
    bal, psy = _q(s49_c.balance), _q(s49_c.psychro)
    mer, cst = _q(s49_d.merkel), _q(s49_d.cost)
    wat, cyc, pub = _q(s49_g.water), _q(s49_g.cycles), _q(s49_a.published)
    out = []

    def add(name, a, b, differs, kind, unit=""):
        a, b = float(a), float(b)
        out.append({"check": name, "a": a, "b": b, "diff": a - b if unit == "K" else a / b - 1,
                    "unit": unit, "differs": differs, "kind": kind})

    add("گرمای مدار (مگاوات)", bal["P"] / 1e6, float(c.data.reg("hrr.power")),
        "دبی و گرم شدن آب فصل @sec-ch48 در برابر توان محک؛ آن فصل گرم شدن را از همین توان ساخته است", "consistency")
    add(r"$UA$ مبدل (مگاوات بر کلوین)", bal["UA_rebuilt"] / 1e6, bal["UA_ch48"] / 1e6,
        "همان رابطه میانگین لگاریتمی، روی عددهای منتشرشده فصل @sec-ch48", "re-run")
    add("عدد مرکل در طراحی", mer["cheb"], mer["simpson"][200],
        "چهار نقطه در برابر دویست بازه؛ همان انتگرال", EXACT)
    add(r"دمای تر، هوای $30$ درجه و $50$ درصد (درجه)", pub["wb_own"], pub["wb_wmo"],
        "ترازنامه اشباع شدن هوا در برابر رابطه‌ای با ضریب تجربی سازمان جهانی هواشناسی؛ فشار بخار اشباع در هر دو از کتاب است", "independent", "K")
    add(r"گرمای نهان در $99.7$ درجه (مگاژول بر کیلوگرم)", psy["hfg_100_cc"] / 1e6, psy["hfg_100_tab"] / 1e6,
        "شیب فشار بخار با فرض گاز ایدئال در برابر جدول بخار", EXACT)
    S = c.data.reg("water22.nist_saturation")
    T, pb = max(zip(S["T_C"], S["p_bar"]), key=lambda tp: abs(c.psat(tp[0]) / 1e5 / tp[1] - 1))
    add(r"فشار بخار اشباع در $%.1f$ درجه، بدترین نقطه جدول (بار)" % T, c.psat(T) / 1e5, pb,
        "رابطه صنعتی در برابر جدول؛ هر دو از یک خانواده صورت‌بندی آب می‌آیند", "consistency")
    add("آب سرد، همان پرکن و همان آب گرم (درجه)", cst["merkel_Tc"], cst["Le_1.00"]["Tc"],
        "مرکل در برابر مدل گام‌به‌گام؛ اولی آب تبخیرشده را از ترازنامه آب حذف می‌کند", EXACT, "K")
    add("آب سرد در مدل گام‌به‌گام (درجه)", cst["conv"][0][1], cst["conv"][2][1],
        "بیست گام در برابر دویست گام", "re-run", "K")
    add("گرما در مدل گام‌به‌گام (مگاوات)", cst["Q_water"] / 1e6, cst["Q_air"] / 1e6,
        "گرمای رفته از آب در برابر گرمای رسیده به هوا؛ معادله‌ها همین را فرض می‌کنند", "consistency")
    add("تبخیر (کیلوگرم بر ثانیه)", wat["E_latent"], wat["E"],
        "برآورد «همه گرما نهان» در برابر مدل گام‌به‌گام برای همان ده مگاوات", EXACT)
    add(r"نمک در دور غلظت $4$، ورودی و خروجی", cyc["solute_in"], cyc["solute_out"],
        "رابطه تخلیه از همین ترازنامه ساخته شده است", "consistency")
    for T, a, b in pub["cobem"]:
        add(r"عدد مرکل مقاله ۲۰۱۳، هوای $%.0f$ درجه" % T, a, b,
            "برنامه ما در برابر عدد چاپ‌شده؛ هر دو همان معادله مرکل را حل می‌کنند", "published")
    k = max(pub["tst"], key=lambda i: abs(pub["pred"][i] - pub["obs"][i]))
    add("هوای خروجی برج واقعی، بدترین پنج نقطه آزمون (درجه)", pub["pred"][k], pub["obs"][k],
        "مدل، تنظیم‌شده با شش اندازه‌گیری دیگر همان برج؛ یک قاعده ساده با یک ثابت هم همین خطا را دارد", "measured", "K")
    return out


def main():
    r = rows()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(r, fh, ensure_ascii=False, indent=1)
    from homayoun.report import Report
    rep = Report()
    rep.line("Chapter 49 validation rows (independence column)")
    for x in r:
        rep.line(f"a {x['a']:.6g}  b {x['b']:.6g}  diff {x['diff']:+.2e} {x['unit']}  {x['kind'][:24]}"[:78])
    rep.save("companion/ch49/expected/checks.txt")
    return r


if __name__ == "__main__":
    main()
