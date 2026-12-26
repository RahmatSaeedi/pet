"""Chapter 34 checks: every row says what differs between the two routes, and a
sampled number carries its standard error and its history count.
Output: expected/checks.txt; rows() feeds the validation table."""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m, data
import l_hot as lh
import l_vault as lv

IND, PART, SAME, RUN = "مستقل", "تا حدی مستقل: فاصله و کمیت یکی نیست", "همان مدل، دقیق در برابر عددی", "سازگاری"


def rows():
    """(english name, persian name, route 1, route 2, relative se of a sampled route %, independence, what differs)"""
    out = []
    for mat, fa, x in (("Pb", "عبور $2$ سانتی‌متر سرب", 2.0), ("concrete", "عبور $20$ سانتی‌متر بتن", 20.0)):
        xs, bs, ses = c.curve(mat)
        k = int(np.argmin(abs(xs - x)))
        se = ses[k] / bs[k] * 100
        out.append((f"{mat} {x:.0f} cm: B, ours / TG-108", fa + "، با [TG-108]{.ltr}", bs[k], c.archer_b(x, mat), se, IND,
                    "برنامه و هندسه؛ فیزیک پایه مشترک است و داده سطح مقطع [TG-108]{.ltr} را ندیده‌ایم"))
        out.append((f"{mat} {x:.0f} cm: B, ours / GATE", fa + "، با [GATE]{.ltr}", bs[k], m.archer_b(x, *c.gate(mat)), se, IND,
                    "کد دیگر، چشمه نقطه‌ای به جای باریکه موازی، دز بافت به جای کرمای هوا"))
    v, k = lv.konheiser_case(c.r("cyclotron_source")["lambda_cm"])
    out.append(("published vault, 270 cm (uSv/h)", "دیوار $270$ سانتی‌متری منتشرشده", v,
                k["neutron_uSv_h"] + k["capture_gamma_uSv_h"], None, "غیرمستقل؛ فقط مرتبه بزرگی",
                "ترابرد سه‌بعدی با [MCNP6]{.ltr} در برابر یک نمایی؛ گامای خود هدف ($0.030$) در راه دوم نیامده، چون چشمه ما فقط نوترون است؛ $\\lambda$ ما با دیدن همین مقاله انتخاب شده است"))
    a = c.key(32, "patient.self_shield_factor.mc_at_1m") * c.GAMMA * 1.0384
    out.append(("patient constant (uSv m2/(MBq h))", "ثابت دز بیمار در $1$ متر", a, 0.092, 0.2, PART,
                "استوانه آب ما، یک متر از محور، در برابر مقدار [TG-108]{.ltr}؛ دز مؤثر از روبه‌رو با ضریب $1.04$ از کرما ساخته شده است. مقایسه هم‌فاصله با اندازه‌گیری در فصل @sec-ch32 است"))
    lam = m.lam_per_min()
    s = sum(math.exp(-lam * (j + 0.5)) for j in range(60)) / 60.0
    out.append(("R_t: closed form / 60 steps", "$R_t$ شصت دقیقه", m.time_avg_factor(60), s, None, SAME, "انتگرال دقیق در برابر جمع شصت گام یک‌دقیقه‌ای"))
    a1 = c.A_FDG * m.decay_factor(60)
    xx = np.arange(-200.0, 200.0, 0.01) + 0.005
    num = c.GAMMA * a1 * c.FB / (0.8 * 3600.0) * np.sum(1.0 / (1.0 + xx * xx)) * 0.01
    out.append(("one pass: closed form / sum (uSv)", "دز یک عبور در راهرو", lh.corridor_pass(a1, 1.0, 0.8, c.FB), num, None, SAME,
                "راه بی‌پایان در برابر جمع روی $400$ متر"))
    cs, _, q = lv.source()
    t = lv.wall_thickness(q, cs, c.P_B, 1.0)
    out.append(("wall put back in the formula (mSv/a)", "دز پشت دیوار حل‌شده", lv.rate(t) * cs["beam_hours_per_year"], c.P_B, None, RUN,
                "فقط درستی حل معادله؛ درباره فیزیک چیزی نمی‌گوید"))
    return out


def main():
    rep = Report()
    rep.line("Chapter 34 checks: difference = route 2 / route 1 - 1")
    rep.line(f"transmission curve: n = {c.r('mc_settings')['histories']} per thickness; patient MC n = 4000000")
    rep.table(["check", "route 1", "route 2", "diff %", "se %"],
              [[n, a, b, (b / a - 1) * 100, "-" if s is None else f"{s:.2f}"] for n, _, a, b, s, _, _ in rows()],
              ["", ".4g", ".4g", "+.1f", ""], [36, 10, 10, 8, 6])
    rep.save("companion/ch34/expected/checks.txt")


if __name__ == "__main__":
    main()
