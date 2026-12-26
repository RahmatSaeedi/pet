"""Chapter 2 deliverables: the numbers Chapter 2 hands to later chapters,
and the assumptions it added (A-020 ...), both generated from the programs
and the register so that the tables carry the computed numbers. The chapter
prints the five assumptions that move its decision; Appendix D prints every
entry of the register. The full list here is checked against the register.

Writes chapters/02/_02-gen-handover.qmd and chapters/02/_02-gen-assumptions.qmd
and companion/ch02/expected/deliverables.txt.
"""
from __future__ import annotations

from inputs import data
from homayoun.report import Report
from common import write_fragment
import we1_resolution
import we2_necr
import we3_tof
import we4_lafov
import we5_dose
import we7_suv
import we10_photons

FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def fa(x, spec: str = "g") -> str:
    """A number for Persian prose: Persian digits."""
    return format(x, spec).translate(FA)


# [start: solve]
def solve():
    _, _, _, res, _ = we1_resolution.solve()
    sc, peaks, op = we2_necr.solve()
    diam, f_tom, tof, _, _ = we3_tof.solve()
    demand, share, lafov = we4_lafov.solve()
    doses, _, _ = we5_dose.solve()
    suv, e_dc, _ = we7_suv.solve()
    photons = we10_photons.solve()
    s0, s1, s3 = lafov[0], lafov[1], lafov[3]
    rooms = [2 * 60.0 / s[4] * data.reg("fdg.uptake_min") / 60.0
             for s in (s0, s3)]
    return {"op": op[0], "peak": peaks[1.0][0], "res": res, "tof": tof,
            "s0": s0, "s1": s1, "s3": s3, "rooms": rooms,
            "dose": doses[0][3],
            "photons": {x[0]: x[8] for x in photons},
            "cu_parts": [x[6:8] for x in photons if x[0] == "Cu-64"][0],
            "suv": we7_suv.totals(suv["F-18"], e_dc)[0], "f_tom": f_tom}
# [end: solve]


def write_handover(k):
    """Numbers that leave the chapter (short form; detail is in the examples)."""
    g = {n: v[0]["total"] for n, v in k["res"].items()}
    vis = [t for t in k["tof"] if t[0] == "Vision"][0]
    rows = [
        ("غلظت فعالیت در بدن بیمار [FDG]{.ltr} و غلظت قله [NECR]{.ltr} اسکنر آموزشی",
         f"{fa(k['op'], '.1f')} و {fa(k['peak'], '.0f')} کیلوبکرل در میلی‌لیتر",
         "فصل‌های @sec-ch60 و @sec-ch65"),
        (r"تفکیک‌پذیری فضایی $\Gamma$ برای $^{18}\mathrm{F}$، $^{68}\mathrm{Ga}$ و "
         r"$^{82}\mathrm{Rb}$",
         f"{fa(g['F-18'], '.1f')}، {fa(g['Ga-68'], '.1f')} و "
         f"{fa(g['Rb-82'], '.1f')} میلی‌متر", "فصل @sec-ch30"),
        ("بهره زمان پرواز با تفکیک‌پذیری زمانی ۲۱۴ پیکوثانیه، بدن ۳۰ سانتی‌متری",
         f"{fa(vis[3][1] / k['f_tom'], '.1f')} تا {fa(vis[3][1], '.1f')} برابر، "
         "بسته به توزیع خطای زمان (گاوسی یا لبه‌تیز)", "فصل @sec-ch60"),
        ("تولید روزانه [FDG]{.ltr}: امروز؛ اسکنر بلند با همان فعالیت تزریقی؛ "
         "اسکنر بلند با نصف فعالیت تزریقی",
         f"{fa(k['s0'][8], '.1f')}؛ {fa(k['s1'][8], '.1f')}؛ "
         f"{fa(k['s3'][8], '.1f')} گیگابکرل",
         "فصل‌های @sec-ch05، @sec-ch28 و @sec-ch29"),
        ("دز مؤثر ۲۵۰ مگابکرل [FDG]{.ltr}، بدون [CT]{.ltr}",
         f"{fa(k['dose'], '.2f')} میلی‌سیورت", "فصل @sec-ch35"),
        (r"نسبت فعالیت لازم به $^{18}\mathrm{F}$، برای همان تعداد جفت فوتون: "
         r"$^{68}\mathrm{Ga}$، $^{64}\mathrm{Cu}$ و $^{82}\mathrm{Rb}$",
         f"{fa(k['photons']['Ga-68'], '.2f')}، "
         f"{fa(k['photons']['Cu-64'], '.2f')} و "
         f"{fa(k['photons']['Rb-82'], '.0f')} برابر",
         "فصل @sec-ch60؛ این نسبت‌ها فقط شرط شمارش برابرند، نه فعالیت تزریقی"),
        (r"دو ضریب این نسبت برای $^{64}\mathrm{Cu}$: ضریب پوزیترون و ضریب زمان‌بندی",
         f"{fa(k['cu_parts'][0], '.2f')} و {fa(k['cu_parts'][1], '.2f')}",
         "فصل @sec-ch03"),
        ("عدم قطعیت یک [SUV]{.ltr} ناشی از دستگاه‌ها، یک انحراف معیار",
         f"{fa(100 * k['suv'], '.1f')} درصد", "فصل @sec-ch30"),
    ]
    lines = ["| کمیت | مقدار | در کدام فصل به کار می‌رود؟ |", "|:--------|:------|:-----|"]
    for a, b, c in rows:
        lines.append(f"| {a} | {b} | {c} |")
    lines += ["", ": عددهایی که فصل‌های دیگر از این فصل می‌گیرند. همه نتیجه "
              "آموزشی‌اند. {#tbl-ch02-handover}"]
    write_fragment("handover", "deliverables.py", lines)


NM = "پزشکی هسته‌ای"
MP = "فیزیک پزشکی"
TEST = "آزمون پذیرش اسکنر خریداری‌شده (فصل ۶۵)"
PROT = "پروتکل مصوب و داده بهره‌برداری (فصل ۶۰)"
EDU = "فقط برای آموزش"
PRINTED = ("A-020", "A-021", "A-023", "A-026", "A-027")   # lines in the chapter


def assumption_rows():
    """(ledger id, text with the register's values, owner, what replaces it).

    The text is authored; every number in it is read from the register."""
    reg = data.reg
    h = lambda k, spec="g": fa(reg("hs1." + k), spec)        # noqa: E731
    p = lambda k: reg("pet_protocol." + k)                   # noqa: E731
    mbq = reg("dose_coeff.planning_MBq")
    win = p("windows_min")
    comp = reg("suv_budget.components")
    cap = reg("scanner_choice.relative_capex")
    wts = reg("scanner_choice.weights")
    series = reg("hs1.decay_series")
    sl = reg("teach02.slice")
    jr = reg("teach02.journey")
    head, old = reg("teach02.head_scanner"), reg("teach02.old_scanner")
    return [
        ("A-020", f"اسکنر آموزشی: آهنگ هم‌زمانی‌های درست {h('trues_kcps_per_kBqmL')} هزار و آهنگ "
         f"تکی‌ها {h('singles_Mcps_per_kBqmL')} میلیون در ثانیه برای هر کیلوبکرل در "
         f"میلی‌لیتر؛ کسر پراکندگی {h('scatter_fraction')}؛ کسر جفت‌های آشکارساز که هم‌زمانی‌شان "
         f"پذیرفته می‌شود {h('coinc_pair_fraction')}؛ پهنای پنجره زمانی {h('ctw_ns')} و زمان مرده "
         f"{h('deadtime_ns')} نانوثانیه", MP, TEST),
        ("A-021", f"زمان اسکن {fa(p('safov_acq_min'))} دقیقه و کارهای دیگر هر نوبت "
         f"{fa(p('overhead_min'))} دقیقه", NM, PROT),
        ("A-022", f"بیمار {fa(p('body_mass_kg'))} کیلوگرمی با حجم "
         f"{fa(p('body_volume_L'))} لیتر", NM, PROT),
        ("A-023", "فعالیت تزریقی برنامه‌ریزی برای شش مطالعه: " + "، ".join(
            fa(v) for v in mbq.values()) + " مگابکرل (@tbl-ch02-we5)", NM,
         "تصمیم پزشکی هسته‌ای"),
        ("A-024", "پهنای بلور " + " یا ".join(
            fa(v) for v in reg("hs1.crystal_mm")) +
         " میلی‌متر؛ هر بلور با حسگر خودش", MP, TEST),
        ("A-025", "قطر بدن " + "، ".join(
            fa(v) for v in p("object_diameters_cm")) + " سانتی‌متر", NM, PROT),
        ("A-026", f"فعالیت تزریقی با اسکنر بلند: {fa(p('lafov_activity_factor'))} "
         "برابر فعالیت تزریقی امروز", NM, PROT),
        ("A-027", "عدم قطعیت کمیت‌هایی که [SUV]{.ltr} از آن‌ها حساب می‌شود: کالیبراسیون اسکنر "
         f"{fa(100 * comp['scanner_calibration'])}"
         f"، دزکالیبراتور {fa(100 * comp['dose_calibrator'])} و رانش "
         f"{fa(100 * comp['cross_calibration_drift'])} درصد؛ وزن بیمار "
         f"{fa(comp['weight_kg'])} کیلوگرم؛ ثبت زمان {fa(comp['clock_offset_min'])} "
         "دقیقه", MP, "سوابق کنترل کیفیت (فصل ۳۰)"),
        ("A-028", "زمان جذب و اسکن هر نوکلئید (@tbl-ch02-budget)", NM, PROT),
        ("A-029", f"هزینه اسکنر بلند {fa(cap['lafov'])} برابر کوتاه؛ وزن معیارها "
         + "، ".join(fa(v) for v in wts.values()), "مرجع طراحی",
         "پیشنهاد فروشندگان (فصل ۶۲)"),
        ("A-030", "سری اندازه‌گیری ساختگی پنج لوله آلومینیمی", MP, EDU),
        ("A-031", "یک اسکن خیالی برای آزمودن [NEC]{.ltr}: "
         + "، ".join(fa(v) for v in reg("teach02.nec_mc")[:3])
         + " هم‌زمانی درست، پراکنده و تصادفی", MP, EDU),
        ("A-032", "کسر فوتون‌هایی که پس از برهم‌کنش در بلور پذیرفته می‌شوند: "
         f"{fa(reg('teach02.window_acceptance'))}", MP, TEST),
        ("A-033", "دو کران دز: هیچ فوتون نابودی انرژی‌اش را در بدن به جا نگذارد، یا همه به جا بگذارند",
         MP, EDU),
        ("A-034", "فعالیت مانده در سرنگ پس از تزریق "
         f"{fa(100 * reg('teach02.syringe_residual'))} درصد", MP,
         "سوابق مرکز (فصل ۶۰)"),
        ("A-035", "مقطع خیالی سینه، به نیم‌قطرهای "
         + " و ".join(fa(v) for v in sl["half_axes_cm"])
         + " سانتی‌متر، برای ساختن تصویر", MP, EDU),
        ("A-036", f"شبیه‌سازی مونت‌کارلوی {fa(jr['events'] / 1e6)} میلیون جفت فوتون در بدنی به طول "
         f"{fa(jr['length_cm'])} سانتی‌متر", MP, EDU),
        ("A-037", f"سری واپاشی: غلظت آغازی {fa(series[0])} کیلوبکرل در میلی‌لیتر، "
         f"{fa(series[1])} ساعت، اندازه‌گیری‌های {fa(series[2] / 60)} دقیقه‌ای", MP, EDU),
        ("A-038", f"اسکنر سر: قطر حلقه {fa(head['ring_mm'])} و پهنای بلور "
         f"{fa(head['crystal_mm'])} میلی‌متر", MP, EDU),
        ("A-039", f"اسکنر دست‌دوم: آهنگ هم‌زمانی‌های درست {fa(old['trues_kcps_per_kBqmL'])} هزار در "
         f"ثانیه برای هر کیلوبکرل در میلی‌لیتر، پهنای پنجره زمانی {fa(old['ctw_ns'])} و زمان مرده "
         f"{fa(old['deadtime_ns'])} نانوثانیه", MP, EDU),
    ]


def write_assumptions():
    """Table of the chapter's main assumptions. Every id of the register must appear exactly once in the
    list (a missing, extra or repeated id stops the program)."""
    inreg = set()
    for node in data.register().values():
        if isinstance(node, dict):
            for e in node.values():
                if isinstance(e, dict):
                    aid = str(e.get("ledger", ""))
                    if aid.startswith("A-0") and 20 <= int(aid[2:]) <= 39:
                        inreg.add(aid)
    rows = assumption_rows()
    if sorted(r[0] for r in rows) != sorted(inreg):
        raise SystemExit(f"assumption ids differ from the register: "
                         f"{sorted(inreg ^ {r[0] for r in rows})}")
    lines = ["| شناسه | فرض و مقدار آن | مسئول | با چه داده‌ای جایگزین می‌شود؟ |",
             "|:---|:------------|:----|:--------|"]
    for aid, text, owner, close in rows:
        if aid in PRINTED:
            lines.append(f"| [{aid}]{{.ltr}} | {text} | {owner} | {close} |")
    lines += ["", ": پنج فرض آموزشی که تصمیم این فصل درباره فعالیت تزریقی به آن‌ها بستگی دارد. "
              "{#tbl-ch02-assumptions}"]
    write_fragment("assumptions", "deliverables.py", lines)
    return sorted(rows)


def main():
    k = solve()
    write_handover(k)
    ent = write_assumptions()
    r = Report()
    ids = [e[0] for e in ent]
    r.kv("assumptions added by Chapter 2", f"{ids[0]} ... {ids[-1]} ({len(ids)})")
    r.kv("uptake rooms (SAFOV / LAFOV half A)",
         f"{k['rooms'][0]:.2f} / {k['rooms'][1]:.2f}")
    r.kv("printed in the chapter", ", ".join(PRINTED))
    r.save("companion/ch02/expected/deliverables.txt")


if __name__ == "__main__":
    main()
