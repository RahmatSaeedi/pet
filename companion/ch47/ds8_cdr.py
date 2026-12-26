"""DS-VIII task 5 and the report: what each station does to its input, what a handed-over
assumption does, the discrepancy table and the numbers of chapter 8 of the report."""
from __future__ import annotations

import ds8_found as fo
import ds8_lib as L
import ds8_pool as po
from ds8_lib import M

SRC = "companion/ch47/ds8_cdr.py"
TEACH = "نتیجه آموزشی — مقدار طراحی نیست."


def outputs(a: float) -> dict:
    """Every output of the chain for one ground acceleration a (g)."""
    r, t = L.roof(), L.tank()
    s, q = L.box(r["stiff"] * a), L.box(r["soft"] * a)
    return dict(a=a, V=s["V"], T=s["T"], Tsoft=q["T"], eta=L.slosh(a)["eta"], wet=L.wall(a)["total"],
                nobend=L.wall_inputs()["heat"], f_const=L.flotation(t["f0"], L.KV * a, False),
                f_both=L.flotation(t["f0"], L.KV * a, True))


def chain() -> dict:
    c = L.classes()
    A, D = outputs(c["SC-A"]["a"]), outputs(c["SC-D"]["a"])
    P = outputs(1.1 * c["SC-D"]["a"])
    return {k: dict(A=A[k], D=D[k], ratio=(D[k] / A[k] if A[k] else None), plus=100 * (P[k] / D[k] - 1)) for k in D}


def assumptions(cls: str = "SC-D", frac: float = 0.15) -> list:
    """(name, answer as it stands, answer with ONE assumption changed, larger over smaller, class
    ratio, class ratio after the change) at a class. frac: error of the building frequency.
    "coef": the change multiplies something; "form": it changes the form of the relation."""
    d, c = L.classes()[cls]["a"], chain()
    shift = [k * d for x, k in L.box_frequency_shift() if abs(abs(x - 1) - frac) < 1e-6]
    v, f, t = po.variations(d), L.footing(), L.tank()
    box, wet = L.roof()["soft"] * d, L.wall(d)["total"]
    ra, rw, rt = c["a"]["ratio"], c["wet"]["ratio"], 1 / c["f_const"]["ratio"]
    fc = L.flotation(t["f0"], L.KV * d, False)
    rows = [("stiffer", "coef", box, shift[-1], ra, ra), ("softer", "coef", box, shift[0], ra, ra),
            ("flexible", "coef", wet, v["flexible"], rw, None), ("no_own", "coef", wet, v["no_own"], rw, None),
            ("half", "coef", f["kh"], f["half"] * f["kh"], ra, ra),
            ("held", "form", wet, L.wall_inputs()["heat"], rw, 1.0), ("water", "form", fc, t["f0"], rt, 1.0)]
    return [(n, k, x, y, max(x, y) / min(x, y), q, q2) for n, k, x, y, q, q2 in rows]


def chain_table() -> str:
    c = chain()
    name = [("a", r"شتاب بیشینه زمین ($g$)", ".3f"), ("V", r"جعبه سفت: برش هر مهار ($\mathrm{kN}$)", ".1f"),
            ("T", r"جعبه سفت: کشش هر مهار دور ($\mathrm{kN}$)", ".1f"),
            ("Tsoft", r"جعبه $4\ \mathrm{Hz}$: کشش هر مهار دور ($\mathrm{kN}$)", ".1f"),
            ("wet", r"دیوار کنسول: تنش وجه تر ($\mathrm{MPa}$)", ".2f"),
            ("nobend", r"دیواری که خم نمی‌شود: بزرگی تنش خمشی ($\mathrm{MPa}$)", ".3f"),
            ("f_const", "ضریب شناوری در سیل، اگر وزن آب ثابت بماند", ".3f"),
            ("f_both", "ضریب شناوری در سیل، اگر وزن آب هم کم شود", ".3f")]
    rows = []
    for k, n, sp in name:
        x = c[k]
        p = "$0$" if abs(x["plus"]) < 0.05 else M(x["plus"], "+.1f")
        rows.append([n, M(x["A"], sp) if x["A"] else "$0$", M(x["D"], sp), M(x["ratio"], ".2f") if x["ratio"] else "از صفر", p])
    return L.table(["کمیت", "[SC-A]{.ltr}", "[SC-D]{.ltr}", "جواب [SC-D]{.ltr} تقسیم بر جواب [SC-A]{.ltr}", "تغییر جواب [SC-D]{.ltr} وقتی ورودی ده درصد بیشتر شود (٪)"],
                   rows, "ورودی همه سطرها همان نسبت $2.54$ را دارد. نسبت جواب‌ها از یک کمیت به کمیت دیگر فرق می‌کند. درصدها بر پایه جواب خود [SC-D]{.ltr} است. " + TEACH,
                   "tbl-ch47-ds8-chain", SRC, [":------", "--:", "--:", "--:", "--:"], [38, 11, 11, 18, 22])


def assume_table() -> str:
    text = {"stiffer": (r"شتاب جعبه $4\ \mathrm{Hz}$ ($g$)", "بسامد ساختمان $15$ درصد بیشتر", ".2f"),
            "softer": (r"شتاب جعبه $4\ \mathrm{Hz}$ ($g$)", "بسامد ساختمان $15$ درصد کمتر", ".2f"),
            "flexible": (r"تنش کنسول ($\mathrm{MPa}$)", "دیوار سفت نباشد", ".2f"),
            "no_own": (r"تنش کنسول ($\mathrm{MPa}$)", "جرم دیوار حساب نشود", ".2f"),
            "half": ("ضریب نیروی افقی پی", "شتاب زمین نصف نشود", ".3f"),
            "held": (r"تنش پای دیوار ($\mathrm{MPa}$)", "به جای کنسول، دیواری که خم نمی‌شود (آب سرد)", ".3f"),
            "water": ("ضریب شناوری در سیل", "وزن مؤثر آب هم کم شود", ".3f")}
    rows = []
    for n, k, x, y, q, c, c2 in assumptions():
        a, b, sp = text[n]
        last = M(c, ".2f") if k == "coef" else f"از {M(c, '.2f')} به {M(c2, '.2f')}"
        rows.append([a, b, M(x, sp), M(y, sp), M(q, ".2f") if k == "coef" else "شکل رابطه عوض می‌شود", last])
    return L.table(["کمیت", "تنها فرضی که عوض شد", "پیش از تغییر", "پس از تغییر", "اثر فرض: نسبت دو جواب", "اثر رده: نسبت جواب دو رده"], rows,
                   "در هر سطر فقط یک فرض عوض شده است. پنج سطر اول فقط ضریبی را عوض می‌کنند و اثرشان در این تغییرها از اثر رده کمتر است. دو سطر آخر شکل رابطه را عوض می‌کنند و تعیین می‌کنند رده در آن حساب اثری دارد یا نه. همه نسبت‌ها بزرگ‌تر به کوچک‌ترند؛ پس $1.28$ همان $0.78$ جدول پیش است. سطر پی در تراز $475$ ساله است و بقیه در [SC-D]{.ltr}. " + TEACH,
                   "tbl-ch47-ds8-assume", SRC, [":-----", ":------", "--:", "--:", "--:", "--:"], [24, 27, 11, 11, 13, 14])


def ledger_rows() -> list:
    f, t, r, w, s = L.footing(), L.tank(), L.roof(), L.wall_inputs(), L.slosh(1.0)
    b = fo.bearing()
    up = f["elastic475"] / f["kh"]
    q = L.R("ch46.seismic")
    r46 = q["sa_convective_g"] / q["sa_impulsive_g"]
    return [
        ["ضریب نیروی افقی در تراز $475$ ساله", f"{M(f['kh'], '.3f')} (@exm-ch47-we1)؛ {M(f['elastic475'], '.3f')} (از @sec-ch45)", M(up, ".2f") + " برابر",
         f"دو گام: شتاب زمین را نصف نکنیم، $2$ برابر؛ بعد به جای آن، برش پایه ساختمان تقسیم بر وزنش را بگذاریم، {M(f['per_g'], '.2f')} برابر", "تعریف", "نوشتن اینکه ضریب مال کدام جرم است"],
        ["شتاب بام تقسیم بر شتاب زمین", f"{M(r['up'], '.2f')}؛ {M(r['mean_up'], '.1f')} (@sec-ch45-i-isrs)", "حدود " + M(round(100 * (r["mean_up"] / r["up"] - 1), -1), "+.0f") + " درصد، بر پایه عدد اول",
         "ساختمان همان است؛ یک رکورد در برابر میانگین $400$ رکورد", "پایه", "نوشتن رکورد یا میانگین کنار عدد"],
        ["کشش وجه تر، پای دیوار استخر، آب سرد", rf"$3.07$ (@tbl-ch46-combine)؛ {M(w['water'], '.3f')} و {M(w['heat'], '.3f')} (@tbl-ch46-twowalls)؛ یکا $\mathrm{{MPa}}$", "حدود دو برابر",
         "عدد اول تنش دو دیوار را جمع کرده است. خود فصل می‌گوید این جمع تنش هیچ دیواری نیست", "تعریف", "نقشه دیوار و تکیه‌گاه‌هایش"],
        ["شتاب طیفی موج استخر تقسیم بر شتاب جرم همراه دیوار", rf"$0.1/0.3={r46:.2f}$ (@sec-ch46-d3-response)؛ ${s['ratio']:.3f}$ (رکورد این کارگاه)", M(r46 / s["ratio"], ".1f") + " برابر",
         rf"اولی فرض است. رکورد کارگاه زیر $0.4$ هرتز نوسانی ندارد و بسامد موج استخر ${1 / s['T']:.2f}$ هرتز است", "پایه", r"طیف ساختگاه تا دوره تناوب $4$ ثانیه"],
        ["ضریب ایمنی پی نواری", rf"{M(b['none'], '.2f')}؛ {M(b['upper'], '.2f')}؛ {M(L.val(47, 'bearing.fs_strip_Ngamma_with_surcharge'), '.2f')} (@sec-ch47-u-handover)", M(100 * (L.val(47, 'bearing.fs_strip_Ngamma_with_surcharge') / b["none"] - 1), "+.0f") + " درصد، سوم بر پایه اول",
         r"فقط $N_\gamma$ فرق دارد: بدون سربار؛ کران بالای بدون سربار؛ با سربار", "پایه", r"نوشتن $N_\gamma$ کنار ضریب"],
        ["ضریب شناوری مخزن خالی", f"{M(t['f2'], '.2f')}؛ {M(t['f0'], '.3f')} (@sec-ch47-g-uplift)", M(100 * (1 - t["f0"] / t["f2"]), ".0f") + " درصد کمتر، بر پایه عدد اول",
         rf"فقط عمق سطح آب عوض شده: از $2$ به ${t['zflood']:.2f}$ متر", "پایه", "تراز آب کنار ضریب"],
        [r"حجم «استخر» ($\mathrm{m^3}$)", "$280$ (@sec-ch46-c2-hydro)؛ $240$ هندسی و $200$ آب (@sec-ch36-e-dec)", "$17$ درصد، $280$ بر پایه $240$",
         r"دو استخر آموزشی: $10\times4\times7$ متر، و سطح $24$ متر مربع با عمق $10$ متر", "تعریف", "یک استخر برای همه فصل‌ها"],
        ["شتاب چهار رده", "@tbl-ch45-classes و کار ۱", "هیچ", "هر دو از همان سه نقطه و همان خط راست آمده‌اند. این هم‌خوانی چیزی را وارسی نمی‌کند", "—", "—"],
    ]


def ledger() -> str:
    rows = [[i] + r for i, r in zip("۱۲۳۴۵۶۷۸", ledger_rows())]
    return L.table(["", "کمیت", "عددها و جایشان", "اختلاف", "علت", "گونه", "چه چیزی روشنش می‌کند؟"], rows,
                   "کمیت‌هایی که با یک نام دو یا چند مقدار دارند، در بخش هشتم و یک بار در فصل @sec-ch36، و یک هم‌خوانی که چیزی را وارسی نمی‌کند. " + TEACH,
                   "tbl-ch47-ds8-ledger", SRC, [":-:", ":----", ":------", ":----", ":-------", ":--:", ":-----"], [3, 15, 23, 13, 24, 7, 15])


def cdr() -> str:
    c, t, w, h = chain(), L.tank(), fo.waters(), L.classes()
    x = po.variations(h["SC-D"]["a"])
    r = [
        ["چه می‌لرزد؟", "شتاب بیشینه زمین، [SC-A]{.ltr} تا [SC-D]{.ltr}", f"{M(c['a']['A'], '.2f')} تا {M(c['a']['D'], '.2f')} $g$", "منحنی خطر آموزشی؛ رده‌ها ساخته این کتاب‌اند"],
        ["جعبه بام؟", "کشش هر مهار دور، جعبه سفت", rf"$0$ تا ${c['T']['D']:.0f}\ \mathrm{{kN}}$", rf"یک رکورد؛ ساختمان کشسان؛ بدون شتاب قائم (با آن، [SC-A]{{.ltr}} هم ${L.box(L.roof()['up'] * h['SC-A']['a'], L.KV * L.roof()['up'] * h['SC-A']['a'])['T']:.1f}\ \mathrm{{kN}}$)"],
        ["جعبه بام؟", r"همان، جعبه $4\ \mathrm{Hz}$", rf"${c['Tsoft']['A']:.0f}$ تا ${c['Tsoft']['D']:.0f}\ \mathrm{{kN}}$", "همان؛ مهار شاید پیش از رسیدن به این نیرو بشکند"],
        ["دیوار استخر؟", "تنش وجه تر: کنسول؛ دیواری که خم نمی‌شود", rf"${c['wet']['A']:.1f}$ تا ${c['wet']['D']:.1f}$؛ $\pm{c['nobend']['D']:.3f}\ \mathrm{{MPa}}$", "ترک‌نخورده و سفت؛ دیوار واقعی هیچ‌کدام نیست"],
        ["دیوار استخر؟", "همان کنسول در [SC-D]{.ltr}، اگر دیوار سفت نباشد", rf"${x['flexible_water']:.1f}$ تا ${x['flexible']:.1f}\ \mathrm{{MPa}}$", "برآورد؛ عدد اول با جرم آب، دومی بدون آن"],
        ["مخزن مدفون؟", "ضریب شناوری: آب در عمق $2$ متر؛ در تراز سیل", f"{M(t['f2'], '.2f')}؛ {M(t['f0'], '.3f')}", "خالی، بدون اصطکاک، بدون زلزله؛ برای عدد دوم، آب زیر مخزن هم به تراز سیل رودخانه رسیده باشد"],
        ["مخزن مدفون؟", "بالا آمدن آبی که ضریب را از تراز سیل به یک می‌رساند", rf"${100 * t['rise']:.0f}\ \mathrm{{cm}}$، یا ${t['dp']:.1f}\ \mathrm{{kPa}}$ زیر کف", "همان"],
        ["آب‌ها؟", "حجم آب با حاشیه، اگر آتش و خالی شدن همه استخر با هم رخ دهند", rf"${w['scenario']:.0f}\ \mathrm{{m^3}}$", "سناریویی که نشان نداده‌ایم رخ می‌دهد"],
    ]
    return L.table(["پرسش", "کمیت", "مقدار", "شرط"], r,
                   "عددهای اصلی فصل هشت گزارش طراحی مفهومی. همه محاسبه‌شده در این کتاب با ورودی آموزشی‌اند. " + TEACH,
                   "tbl-ch47-ds8-cdr", SRC, [":----", ":-------", ":----", ":------"], [14, 36, 22, 28])


def main():
    rep = L.Report()
    rep.line("DS-VIII task 5: the same input ratio at every station")
    rep.line("output        SC-A      SC-D   D over A   +10 percent in -> percent out")
    for k, x in chain().items():
        q = f"{x['ratio']:9.3f}" if x["ratio"] else "  from 0 "
        rep.line(f"{k:9s} {x['A']:9.3f} {x['D']:9.3f} {q} {x['plus']:12.2f}")
    rep.line()
    for cls, frac in (("SC-D", 0.15), ("SC-A", 0.15), ("SC-D", 0.10)):
        rep.line(f"{cls}, building frequency {100 * frac:.0f} percent; one assumption changed")
        for n, k, x, y, q, c, c2 in assumptions(cls, frac):
            tail = f"class ratio {c:5.2f}" + (f" -> {c2:4.2f}" if k == "form" else "")
            rep.line(f"  {n:9s} {k}  {x:7.3f} -> {y:7.3f}   ratio {q:5.2f}   {tail}")
    x = [y for n, _, _, y, *_ in assumptions() if n in ("stiffer", "softer")]
    rep.kv("box, one end to the other (30 percent)", max(x) / min(x), ".2f")
    L.save("ds8_cdr", rep)
    L.write_fragment("_47-gen-ds8-chain.qmd", chain_table())
    L.write_fragment("_47-gen-ds8-assume.qmd", assume_table())
    L.write_fragment("_47-gen-ds8-ledger.qmd", ledger())
    L.write_fragment("_47-gen-ds8-cdr.qmd", cdr())


if __name__ == "__main__":
    main()
