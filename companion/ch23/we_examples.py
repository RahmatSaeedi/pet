"""Worked examples of Chapter 23 (checks of the hand solutions):
WE 23-1 centreline temperature, WE 23-2 gap-conductance sensitivity,
WE 23-4 the lutetium target, WE 23-5 numerical stack, WE 23-7 the thermal
hand-over record (generated table). WE 23-3 is l_screening.py and WE 23-6
is l_transient.py.

    python companion/ch23/we_examples.py
"""
import contextlib
import io
import math
import os

import numpy as np

from common import ROOT, Report, model, prop, save, t23
import capsule
import summation
from l_screening import sensitivities
from l_source import sources


def we1(src):
    c = capsule.chain("TeO2", src=src)
    rep = Report()
    rep.line("TeO2 capsule in the trap centre, midplane (He, 50 um): chain of 23.2.6")
    rep.kv("q per gram (gamma + neutron + local)", c["q"], ".3f", "W/g")
    rep.kv("q'''", c["q3"], ".4e", "W/m3")
    rep.kv("q' target, q' wall", f"{c['q1']:.1f}, {c['q1_w']:.1f}", "", "W/m")
    rep.kv("h convection", c["h"], ".0f", "W/(m2 K)")
    rep.kv("h_gap (gas + radiation)", c["gap"]["h"], ".1f", "W/(m2 K)")
    rep.kv("jump distance g (each wall)", c["gap"]["g"] * 1e6, ".3f", "um")
    rep.kv("gas k at the gap mean T", c["gap"]["k_g"], ".4f", "W/(m K)")
    for k, lab in (("t_wo", "wall, water side"), ("t_wi", "wall, gap side"),
                   ("t_s", "target surface"), ("t_c", "target centre")):
        rep.kv(lab, c[k], ".2f", "C")
    rep.kv("mean kappa of the target", c["k_t_avg"], ".4f", "W/(m K)")
    lay = [model.Layer("TeO2", c["r_t"], lambda tc: capsule.oxide_kappa("TeO2", tc), c["q3"], 80),
           model.Layer("Al", c["r_t"] + (c["r_o"] - c["r_i"]), c["k_w"], src["wall"]["q3"] * 1e6, 10)]
    rc, tv, it = model.radial_fv(lay, c["h"], c["t_b"], gaps={0: c["gap"]["h"]})
    t0 = tv[0] + c["q3"] * rc[0] ** 2 / (4 * capsule.oxide_kappa("TeO2", tv[0]))
    rep.kv("source shape factor f_c", c["f_c"], ".3f")
    rep.kv("chain, uniform source", capsule.chain("TeO2", src=capsule.uniform(src))["t_c"], ".2f", "C")
    rep.kv("check: finite volumes, uniform, 80 + 10 cells", t0, ".2f", "C")
    save(rep, "we1_centre")
    return c


def we1_moo3(src):
    """WE 23-1 since round two: the MoO3 capsule (its own heating, conductivity
    and material temperatures); the TeO2 file we1_centre stays for Ch 24, 31."""
    c = capsule.chain("MoO3", src=src)
    d = src["targets"]["MoO3"]
    s = sensitivities("MoO3", src, "He")
    rep = Report()
    rep.line("WE 23-1: MoO3 capsule in the trap centre, midplane (He, 50 um)")
    rep.kv("gamma, neutron, own reactions", f"{d['q_g']:.3f}, {d['q_n']:.4f}, {d['q_l']:.3f}", "", "W/g")
    rep.kv("q per gram", d["q"], ".3f", "W/g")
    rep.kv("rho, R", f"{d['rho']:.3f} g/cm3, {d['r'] * 10:.1f} mm")
    rep.kv("length of 10 g", d["L"], ".3f", "cm")
    rep.kv("q'''", c["q3"], ".4e", "W/m3")
    rep.kv("q' target, q' wall", f"{c['q1']:.1f}, {c['q1_w']:.1f}", "", "W/m")
    rep.kv("film dT", c["t_wo"] - c["t_b"], ".2f", "K")
    rep.kv("wall dT", c["t_wi"] - c["t_wo"], ".2f", "K")
    rep.kv("gap mean T", 0.5 * (c["t_s"] + c["t_wi"]), ".1f", "C")
    rep.kv("h_gap (gas + radiation)", c["gap"]["h"], ".1f", "W/(m2 K)")
    rep.kv("gap dT", c["t_s"] - c["t_wi"], ".2f", "K")
    rep.kv("surface T_s", c["t_s"], ".2f", "C")
    rep.kv("kappa at T_s", capsule.oxide_kappa("MoO3", c["t_s"]), ".4f", "W/(m K)")
    rep.kv("kappa at T_c", capsule.oxide_kappa("MoO3", c["t_c"]), ".4f", "W/(m K)")
    rep.kv("mean kappa (Kirchhoff)", c["k_t_avg"], ".4f", "W/(m K)")
    rep.kv("source shape factor f_c", c["f_c"], ".3f")
    rep.kv("target drop", c["t_c"] - c["t_s"], ".2f", "K")
    rep.kv("centre T_c", c["t_c"], ".2f", "C")
    rep.kv("u_T centre (1 sd, A-448)", s["uT"]["t_c"], ".2f", "K")
    rep.kv("S_q, S_hgap, S_kappa", f"{s['S']['q']['t_c']:.1f}, {s['S']['hgap']['t_c']:.1f}, "
           f"{s['S']['kappa']['t_c']:.1f}", "", "K")
    t_m = prop("MoO3", "melting_C")
    rep.kv("melting temperature (property)", t_m, ".0f", "C")
    rep.kv("(T_m - T_c)/u_T", (t_m - c["t_c"]) / s["uT"]["t_c"], ".1f")
    ar = capsule.chain("MoO3", src=src, gas="Ar")
    rep.kv("same capsule with Ar: T_c", ar["t_c"], ".1f", "C")
    rep.kv("kappa -25 %: drop rises by (1/0.75 - 1) x drop", (c["t_c"] - c["t_s"]) * (1 / 0.75 - 1), ".1f", "K")
    rep.kv("kappa -25 %: linear S_kappa x (-0.25)", s["S"]["kappa"]["t_c"] * -0.25, ".1f", "K")
    rep.kv("own reactions off: T_c", capsule.chain("MoO3", src=src, q_w_g=d["q"] - d["q_l"])["t_c"], ".1f", "C")
    save(rep, "we1_moo3")


def we2(src):
    rep = Report()
    rep.line("WE 23-2: centre temperature against the gap conductance (TeO2)")
    rows = []
    base = capsule.chain("TeO2", src=src)
    for gas in ("He", "Ar", "N2"):
        for gmm in (0.02, 0.05, 0.1, 0.2):
            c = capsule.chain("TeO2", src=src, gas=gas, gap_mm=gmm)
            rows.append([gas, gmm * 1000, c["gap"]["h"], c["t_s"] - c["t_wi"], c["t_c"]])
    rep.table(["gas", "gap um", "h_gap W/m2K", "dT gap K", "T_c C"], rows,
              ["", ".0f", ".0f", ".2f", ".1f"])
    rep.line()
    q1 = base["q1"]
    r = base["r_t"]
    hb = base["gap"]["h"]
    rep.kv("dT_gap = q'/(2 pi R h) at base", q1 / (2 * math.pi * r * hb), ".2f", "K")
    rep.kv("dT_c/d(ln h_gap) = -dT_gap", -q1 / (2 * math.pi * r * hb), ".2f", "K")
    for f in (0.5, 2.0):
        c = capsule.chain("TeO2", src=src, hgap_scale=f)
        rep.kv(f"h_gap x {f:.1f}: T_c", c["t_c"], ".2f", "C")
        rep.kv(f"h_gap x {f:.1f}: slope estimate -dT_gap ln f", -q1 / (2 * math.pi * r * hb) * math.log(f),
               "+.2f", "K")
    hstar = q1 / (2 * math.pi * r * (base["t_c"] - base["t_s"]))
    rep.kv("h_gap at which gap dT = interior dT", hstar, ".0f", "W/(m2 K)")
    save(rep, "we2_gap")


def we4(src):
    rep = Report()
    d = src["targets"]["Lu2O3"]
    rep.line("WE 23-4: enriched Lu2O3 target (10 mg) in the trap")
    rep.kv("gamma, neutron, local W/g", f"{d['q_g']:.3f}, {d['q_n']:.4f}, {d['q_l']:.3f}")
    rep.kv("total q", d["q"], ".3f", "W/g")
    rep.kv("q'''", d["q3"], ".2f", "W/cm3")
    rep.kv("q'", d["q1"], ".4f", "W/cm")
    rep.kv("total power", d["P"], ".4f", "W")
    for gas in ("He", "Ar"):
        c = capsule.chain("Lu2O3", src=src, gas=gas)
        rep.kv(f"{gas}: T_s, T_c", f"{c['t_s']:.2f}, {c['t_c']:.2f}", "", "C")
    tg = src["targets"]["TeO2"]
    rep.kv("q' ratio TeO2 / Lu2O3", tg["q1"] / d["q1"], ".1f")
    save(rep, "we4_lu")


def we5(src):
    rep = Report()
    rep.line("WE 23-5: finite volumes of the whole stack, kappa(T), Ar gap")
    c = capsule.chain("TeO2", src=src, gas="Ar")
    rows = []
    prev = None
    for n in (5, 10, 20, 40, 80, 160):
        lay = [model.Layer("TeO2", c["r_t"], lambda tc: capsule.oxide_kappa("TeO2", tc, "Ar"), c["q3"], n),
               model.Layer("Al", c["r_t"] + (c["r_o"] - c["r_i"]), c["k_w"], src["wall"]["q3"] * 1e6, 8)]
        rc, tv, it = model.radial_fv(lay, c["h"], c["t_b"], gaps={0: c["gap"]["h"]})
        t0 = tv[0] + c["q3"] * rc[0] ** 2 / (4 * capsule.oxide_kappa("TeO2", tv[0], "Ar"))
        rows.append([n, it, t0, (t0 - prev) if prev is not None else float("nan")])
        prev = t0
    rep.table(["cells", "Picard it.", "T centre C", "change K"], rows, ["d", "d", ".3f", ".3f"])
    rep.kv("chain (Kirchhoff) centre, uniform source",
           capsule.chain("TeO2", src=capsule.uniform(src), gas="Ar")["t_c"], ".3f", "C")
    rep.kv("chain, source of the Monte Carlo", c["t_c"], ".3f", "C")
    e = capsule.chain("TeO2", src=src, gas="Ar", expansion=True)
    rep.kv("with thermal expansion of the gap", e["t_c"], ".3f", "C")
    rep.kv("hot gap", e["delta"] * 1e6, ".2f", "um")
    save(rep, "we5_fd")


def we7(src):
    """Thermal hand-over record (generated table)."""
    s = sensitivities("TeO2", src)
    c = s["base"]
    ar = capsule.chain("TeO2", src=src, gas="Ar")
    d = src["targets"]["TeO2"]
    with contextlib.redirect_stdout(io.StringIO()):
        import l_transient
    lp = l_transient.lumped_params(src, capsule.chain("TeO2", src=src))
    sd = summation.after_shutdown()
    with open(os.path.join(ROOT, "companion/ch23/expected/l_loss.txt"), encoding="utf-8") as fh:
        t_sd300 = next(float(ln.split()[-1]) for ln in fh
                       if ln.split()[:2] == ["0.0", "yes"])
    with open(os.path.join(ROOT, "companion/ch23/expected/l_puzzle.txt"), encoding="utf-8") as fh:
        u_diff = next(float(ln.split()[-2]) for ln in fh if ln.startswith("u of the difference"))
    with open(os.path.join(ROOT, "companion/ch23/expected/l_expansion.txt"), encoding="utf-8") as fh:
        hot = {ln.split()[0]: float(ln.split()[-1]) for ln in fh
               if ln.split()[:2] in (["He", "50"], ["Ar", "50"])}
    rows = [
        ("جایگاه و حالت", "مرکز تله شار، میانه ارتفاع قلب، توان $10\\ \\mathrm{MW}$، مدل آموزشی گرمایش", "درس‌های @sec-ch23-c-trap و @sec-ch23-d-source"),
        ("گرمایش گامای $\\mathrm{TeO_2}$", f"${d['q_g']:.2f}\\ \\mathrm{{W/g}}$ (برآورد مدل) [داده نیازمند تأیید]؛ عدم قطعیت آموزشی ۲۵ درصد", "درس‌های @sec-ch23-c-trap و @sec-ch23-i-screening"),
        ("گرمایش کل هدف", f"${d['q']:.2f}\\ \\mathrm{{W/g}}$؛ توان کل ${d['P']:.1f}\\ \\mathrm W$", "درس @sec-ch23-d-source"),
        ("توان خطی هدف و دیواره", f"${c['q1']/100:.2f}$ و ${c['q1_w']/100:.2f}\\ \\mathrm{{W/cm}}$", "درس @sec-ch23-d-source"),
        ("رسانندگی میانگین هدف، پودر فشرده $\\mathrm{TeO_2}$", f"${c['k_t_avg']:.2f}\\ \\mathrm{{W/(m\\,K)}}$ (ماکسول–اوکن؛ عدم قطعیت آموزشی ۲۵ درصد) [داده نیازمند تأیید]", "درس @sec-ch23-e-kappa"),
        ("دمای مرکز (هلیم، ۵۰ میکرومتر)", f"${c['t_c']:.0f}\\ ^\\circ\\mathrm C$، $u_T={s['uT']['t_c']:.0f}\\ \\mathrm K$", "درس @sec-ch23-g-chain"),
        ("دمای مرکز با آرگون", f"${ar['t_c']:.0f}\\ ^\\circ\\mathrm C$ با شکاف سرد", "درس @sec-ch23-g-chain؛ مثال @exm-ch23-we2"),
        ("اختلاف دمای مرکز آرگون و هلیم", f"${ar['t_c'] - c['t_c']:.0f}\\ \\mathrm K$ با شکاف سرد و ${hot['Ar'] - hot['He']:.0f}\\ \\mathrm K$ با شکاف گرم؛ عدم قطعیت اختلاف ${u_diff:.0f}\\ \\mathrm K$", "درس‌های @sec-ch23-f-expansion و @sec-ch23-g-chain"),
        ("دمای سطح بیرونی دیواره", f"${c['t_wo']:.1f}\\ ^\\circ\\mathrm C$", "درس @sec-ch23-g-convection"),
        ("حساسیت غالب", f"گرمایش (${s['S']['q']['t_c']:.0f}\\ \\mathrm K$ بر واحد $\\ln q$) و رسانندگی هدف", "درس @sec-ch23-i-screening"),
        ("رفتار گذرا", f"ثابت زمانی حدود ${lp['tau']:.0f}\\ \\mathrm s$؛ آهنگ گرم شدن بی‌دررو ${c['q']/lp['cp_t']:.1f}\\ \\mathrm{{K/s}}$", "مثال @exm-ch23-loss"),
        ("گامای تأخیری پس از خاموشی (۳۰ روز کار)",
         f"${sd[10.0]['sum_ph']:.2f}$، ${sd[60.0]['sum_ph']:.2f}$ و ${sd[3600.0]['sum_ph']:.3f}$ برابر گرمایش فوتون در زمان کار، در ۱۰ ثانیه، ۱ دقیقه و ۱ ساعت؛ "
         f"بدون خنک‌سازی، دمای مرکز پس از ۵ دقیقه ${t_sd300:.0f}\\ ^\\circ\\mathrm C$",
         "جمع‌زنی [ENDF/B-VIII.0]{.ltr} فصل @sec-ch22؛ مثال @exm-ch23-loss"),
        ("آنچه این تحلیل تصمیم نمی‌گیرد", "حد مجاز دما، حاشیه پذیرش، دسته‌بندی آزمایش", "بازنگری ایمنی آزمایش"),
    ]
    lines = ["<!-- GENERATED by companion/ch23/we_examples.py; do not edit. -->", "",
             "| مورد | مقدار یا وضعیت | جای آن در فصل |", "|--------|------------|----------|"]
    for a, b, cc in rows:
        lines.append(f"| {a} | {b} | {cc} |")
    lines += ["", ": سند تحویل گرمایی کپسول آموزشی اکسید تلوریم برای بازنگری ایمنی آزمایش. همه عددها نتیجه آموزشی‌اند، نه مقدار طراحی. {#tbl-ch23-record}", ""]
    with open(os.path.join(ROOT, "chapters", "23", "_23-gen-record.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    we1(src)
    we1_moo3(src)
    we2(src)
    we4(src)
    we5(src)
    we7(src)


if __name__ == "__main__":
    main()
