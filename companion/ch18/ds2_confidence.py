"""DS-II task 7: how well is each physics number of the report known?

Three lists, all read BY NAME from the owner chapters' printed outputs:
  1. the same quantity from a model of this book and from a published
     calculation (or a Monte Carlo of this book), with the cause of the
     difference as the owner chapter states it;
  2. the same quantity from several published calculations of one core
     (TECDOC-233): which numbers of the report survive a change of
     calculation and which do not (figure ch18-ds2-spread);
  3. the uncertainty statements of Chapters 16 to 18.
New arithmetic: relative differences and ratios only.

Writes expected/ds2_confidence.txt, chapters/18/_18-gen-ds2-check.qmd and
diagrams/data/ch18-ds2-spread.csv, ch18-ds2-range.csv.
"""
from __future__ import annotations

import os

from ds2_lib import R, ROOT, Report, read_kv, read_row, ltr, write_fragment
import ds2_budget
import ds2_cycle
import ds2_positions

PUB = ("CNEA", "ANL", "EIR")


def published_trap() -> list:
    """Trap centre over fuel mean, phi_2: the three published calculations."""
    key = "published centre/fuel: CNEA, ANL, EIR"
    return [read_kv(11, "we5_hrr_model", key, i) for i in range(3)]


def ledger() -> list:
    """(key, quantity, book value, model, reference, reference source)."""
    tr = ds2_positions.trap()
    x = ds2_budget.xenon()
    c = ds2_budget.control()
    f = R("hrr_anl.flux_leu_bol")
    moc = read_row(16, "we6_codes", "cell chain vs ANL")
    anl = tr["anl.bol.trap_centre/fuel_avg"]
    ring = float(read_row(10, "lesson_w", "map, 45/25/5")[2])
    index = float(read_row(10, "lesson_v_state", "model interp. 24.2 %")[3])
    lrm = read_row(14, "we9_lrm", "a table, equal")
    dop = read_row(9, "we11_record", "Doppler d ln k/dT, 1/C")
    swing = 1e5 * (1 / R("hrr_anl.keff_leu_eol") - 1 / R("hrr_anl.keff_leu_bol"))
    return [
        ("kinf9", "k_inf, LEU cell", read_kv(9, "sensitivity",
         "k_inf of the LEU cell (equivalence p)"), "Ch 9 cell", float(moc[4]), "ANL"),
        ("kinf16", "k_inf, LEU cell", float(moc[3]), "Ch 16 chain", float(moc[4]), "ANL"),
        ("k_fresh", "k, fresh core",
         float(read_row(10, "hrr_build", "25 fuel + central water trap")[1]),
         "Ch 10 1-D", R("hrr_anl.keff_leu_fresh"), "ANL"),
        ("k_bol", "k, BOL core", read_kv(11, "l_scurve", "k of the 2D model (target)"),
         "Ch 11 2-D", R("hrr_anl.keff_leu_bol"), "ANL"),
        ("trap10", "trap/fuel phi2", ring, "Ch 10 rings", anl, "ANL"),
        ("trap11", "trap/fuel phi2", tr["ch11.trap_centre/fuel_avg"], "Ch 11 2-D",
         anl, "ANL"),
        ("index", "phi1/phi2 fuel", index, "Ch 10 24.2 %", f[2] / f[3], "ANL BOL"),
        ("lam", "Lambda, us", read_kv(11, "we5_hrr_model", "Lambda, adjoint-weighted"),
         "Ch 11 2-D", R("hrr.generation_time"), "ANL"),
        ("beta", "beta_eff", read_kv(12, "we9_beta_eff", "estimate beta_mix x gamma"),
         "Ch 12 age", R("hrr.beta_eff"), "ANL"),
        ("dop", "dlnk/dT Dop, 1/K", float(dop[1]), "Ch 9 cell", float(dop[2]), "ANL core"),
        ("xe", "xenon in core, pcm", 1e5 * x["worth"], "Ch 14", 1e5 * x["cea"], "CEA"),
        ("step", "burnup step, pcm", float(lrm[5]), "Ch 14 LRM", swing, "ANL"),
        ("crit", "critical, % out", read_kv(15, "l_curve", "sin^2: critical, % withdrawn"),
         "Ch 15 sin^2", read_kv(15, "l_curve", "ANL table, linear interpolation"), "ANL table"),
        ("bank", "four-rod bank", c["mc_bank"], "Ch 15 MC", -c["rods"], "ANL"),
    ]


def uncertainty() -> dict:
    pos = ds2_positions.measured_incore()
    lu = ds2_positions.lu177_trap()
    return dict(uk=read_kv(17, "we5_hrr", "u(k) (%)"),
                uR=read_kv(17, "we5_hrr", "u(R) (%)"),
                u_phi_meas=pos["u_phi_th"], u_lu=lu["u"],
                ce_bias=float(read_row(16, "we3_ce", "VIII.1")[5]),
                ce_tse=1e5 * float(read_row(16, "we3_ce", "VIII.1")[4]),
                ce_se=1e5 * float(read_row(16, "we3_ce", "VIII.1")[3]),
                need=read_kv(15, "l_labs", "rho needed for +-5 days"))


def spread() -> list:
    """(key, values relative to ANL, name of each calculation)."""
    lab = {x["lab"]: x for x in ds2_cycle.labs()}
    a = lab["ANL"]
    pub = dict(zip(PUB, published_trap()))
    return [
        ("days", {n: x["days"] / a["days"] for n, x in lab.items()}),
        ("rho", {n: x["rho"] / a["rho"] for n, x in lab.items()}),
        ("step", {n: x["step"] / a["step"] for n, x in lab.items()}),
        ("fuel", {n: x["g"] / a["g"] for n, x in lab.items()}),
        ("trap", {n: v / pub["ANL"] for n, v in pub.items()}),
    ]


def solve() -> dict:
    rows = [(*t, t[2] / t[4] - 1.0) for t in ledger()]
    return dict(rows=rows, unc=uncertainty(), pub=published_trap(), spread=spread())


NAMES = {"kinf9": "$k_\\infty$ سلول تازه، چهار عامل",
         "kinf16": "$k_\\infty$ سلول تازه، زنجیره محاسبه",
         "k_fresh": "$k$ قلب تازه، مدل یک‌بعدی",
         "k_bol": "$k$ آغاز چرخه، مدل دوبعدی",
         "trap10": "شار مرکز تله شار به سوخت، مدل یک‌بعدی",
         "trap11": "همان نسبت، مدل دوبعدی",
         "index": "$\\phi_1/\\phi_2$ در سوخت",
         "lam": "زمان نسل $\\Lambda$، میکروثانیه", "beta": "$\\beta_\\mathrm{eff}$",
         "dop": "ضریب دوپلر، $10^{-5}$ بر درجه",
         "xe": "ارزش زنون تعادلی، [pcm]{.ltr}",
         "step": "افت واکنش‌پذیری در طول چرخه، [pcm]{.ltr}",
         "crit": "موقعیت بحرانی بانک، درصد بیرون",
         "bank": "ارزش بانک، مونت‌کارلوی ما"}
CAUSE = {"kinf9": "جذب‌هایی که چهار عامل نمی‌شمارند (@sec-ch09-g-uncounted)",
         "kinf16": "کتابخانه آموزشی و روش سلول (@sec-ch16-j-codes)",
         "k_fresh": "ثابت‌ها و هندسه دیگر؛ سه محاسبه منتشرشده هم "
                    f"${min(R('hrr_benchmark_labs.keff_leu_fresh')):.4f}$ تا "
                    f"${max(R('hrr_benchmark_labs.keff_leu_fresh')):.4f}$ می‌دهند (@sec-ch10-f-hrr)",
         "k_bol": "دو گروه انرژی و همگن کردن سوخت (@sec-ch11-f-model)",
         "trap10": "با نقشه سوختگی محک؛ درون بازه سه محاسبه منتشرشده (@sec-ch10-i-limits)",
         "trap11": "دو گروه و همگن کردن؛ کمتر از هر سه محاسبه (@sec-ch11-f-model)",
         "index": "سوختگی یکنواخت به جای نقشه (@sec-ch10-i-limits)",
         "lam": "سرعت گروه حرارتی هر ماده را فقط تا چند درصد می‌دانیم (@sec-ch11-f-model)",
         "beta": "نشمردن پلوتونیم و داده تازه‌تر، در دو جهت مخالف (@sec-ch12-d-betaeff)",
         "dop": "ما سلول را حساب کردیم، [ANL]{.ltr} قلب را (@sec-ch13-c-doppler)",
         "xe": "ضریب $1.5$ ما در برابر محاسبه [CEA]{.ltr} (@sec-ch14-d-worth)",
         "step": "وزن برابر مجموعه‌ها (@sec-ch14-f-core)",
         "crit": "منحنی مربع سینوس به جای جدول (@sec-ch15-d-curve)",
         "bank": "**علت را نمی‌دانیم** (@sec-ch15-i-limits)"}
FMT = {"kinf9": ".3f", "kinf16": ".3f", "k_fresh": ".3f", "k_bol": ".3f",
       "trap10": ".2f", "trap11": ".2f", "index": ".2f", "lam": ".1f",
       "beta": ".5f", "xe": ".0f", "step": ".0f", "crit": ".1f", "bank": ".4f"}


def fragment(d: dict) -> str:
    out = ["<!-- GENERATED by companion/ch18/ds2_confidence.py; do not edit. -->\n\n",
           "| کمیت | ما | منتشرشده | اختلاف | علت، تا جایی که می‌دانیم |\n",
           "|:-----------|-----:|------:|-----:|:-------------|\n"]
    for key, q, mv, ms, rv, rs, rel in d["rows"]:
        if key == "dop":
            a, b = f"{1e5 * mv:.2f}", f"{1e5 * rv:.2f}"
        else:
            a, b = format(mv, FMT[key]), format(rv, FMT[key])
        out.append(f"| {NAMES[key]} | ${a}$ | ${b}$ | ${100 * rel:+.1f}\\,\\%$ "
                   f"| {CAUSE[key]} |\n")
    out.append("\n: چهارده جایی که یک محاسبه کتاب و یک محاسبه منتشرشده کنار هم می‌نشینند. "
               "ارزش زنون منتشرشده از [CEA]{.ltr} است و بقیه از [ANL]{.ltr} "
               "[@iaea_tecdoc233; @iaea_tecdoc643v3]. هیچ‌کدام از دو ستون اندازه‌گیری نیست. "
               "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch18-ds2-check}\n")
    return "".join(out)


def main():
    d = solve()
    r = Report()
    r.line("DS-II task 7: book value against published value (read by name)")
    r.table(["quantity", "book", "source", "published", "", "diff"],
            [[q, mv, ms, rv, rs, f"{100 * rel:+.1f} %"]
             for _, q, mv, ms, rv, rs, rel in d["rows"]],
            ["s", ".6g", "s", ".6g", "s", "s"])
    r.line("diff = book / published - 1")
    by = {x[0]: x for x in d["rows"]}
    r.kv("k, BOL core: difference of rho",
         1e5 * (1 / by["k_bol"][4] - 1 / by["k_bol"][2]), "+.0f", "pcm")
    kr = R("hrr_anl.keff_leu_bol")
    r.kv("k 1 % above 1.02127: drho", 1e5 * (1 / kr - 1 / (1.01 * kr)), ".0f", "pcm")
    p = d["pub"]
    r.kv("trap/fuel, published CNEA, ANL, EIR", ", ".join(f"{v:.2f}" for v in p))
    r.kv("  highest over lowest", max(p) / min(p) - 1, "+.3f")
    r.line()
    r.line("The same core, several published calculations, relative to ANL")
    r.table(["quantity", "lowest", "highest", "high/low"],
            [[k, min(v.values()), max(v.values()), max(v.values()) / min(v.values())]
             for k, v in d["spread"]], ["s", ".3f", ".3f", ".3f"])
    r.line("days: cycle length; rho: excess at the start; step: loss over the")
    r.line("burnup step; fuel: U-235 per year; trap: trap centre / fuel phi2")
    r.line()
    u = d["unc"]
    r.line("Uncertainty statements of Ch 16-18 (1 sd unless stated)")
    r.kv("u(k) from nuclear data, 2-D model", u["uk"], ".3f", "%")
    r.kv("u(trap flux per fission), data", u["uR"], ".3f", "%")
    r.kv("u(phi_th), one gold pair (synthetic)", u["u_phi_meas"], ".2f", "%")
    r.kv("u(A Lu-177), Ch 17 final answer", u["u_lu"], ".2f", "%")
    r.kv("rho needed for +-5 days (Ch 15)", u["need"], ".0f", "pcm")
    r.kv("C/E bias, 16 LEU benchmarks, VIII.1", u["ce_bias"], ".0f", "pcm")
    r.kv("  95 % half-width (t x se); se", f"{u['ce_tse']:.0f}; {u['ce_se']:.0f}", "", "pcm")
    r.save("companion/ch18/expected/ds2_confidence.txt")
    write_fragment("chapters/18/_18-gen-ds2-check.qmd", fragment(d))
    path = os.path.join(ROOT, "diagrams", "data", "ch18-ds2-spread.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("row,x,anl\n")
        for i, (k, v) in enumerate(d["spread"]):
            for n, y in v.items():
                fh.write(f"{-i},{y:.5f},{1 if n == 'ANL' else 0}\n")
    with open(path.replace("spread", "range"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("row,x\n")
        for i, (k, v) in enumerate(d["spread"]):
            fh.write(f"{-i},{min(v.values()):.5f}\n{-i},{max(v.values()):.5f}\n{-i},nan\n")


if __name__ == "__main__":
    main()
