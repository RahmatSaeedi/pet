"""Tests of causes: one thing changed at a time in the 2D core model.

  l_worthcause.txt   why the bank is worth more in burned fuel (lesson
                     d-differential): production or absorption changed
  l_groupshare.txt   share of the blade's absorptions and of its worth above
                     the thermal group (lesson c-absorbers)
  l_targetlimit.txt  the target load carried on to an almost black trap
                     (lesson g-targets), beside the one-parameter formula
  l_uniform.txt      product of peaking factors with one burnup in all fuel
                     (lesson f-map)
  l_inputs.txt       inputs of the comparison of cores, mean heat flux and
                     hot spot of each core (lessons h-trade and i-loop)
  l_bank.txt         the eight published positions of the bank, with the
                     generated table chapters/15/_15-gen-bank.qmd
"""
from __future__ import annotations

import os
from dataclasses import replace

import numpy as np

from common import R, BETA, model, cores, Report, ROOT, read_kv
import laboratories
import studies

M = cores.m11


def is_fuel(m) -> bool:
    return m.nsf[1] > 0


def changed(mesh, f):
    """The same mesh with f applied to every material that holds fuel."""
    return mesh.with_mats(mats=[f(m) if is_fuel(m) else m for m in mesh.mats])


def rods_in_out(cmap, f=lambda m: m, dsa=None) -> dict:
    """k without and with the four rods, the worth, and what the rods absorb
    as a share of all neutrons lost and of all neutrons produced."""
    ctrl = frozenset(cores.control_positions(cmap))
    out = M.solve(changed(cores.build(cmap), f), False)
    ins = M.solve(changed(cores.build(cmap, ctrl, 0.0, None, dsa), f), False)
    mesh, n, V = ins["mesh"], ins["mesh"].n, ins["mesh"].volumes()
    cells = np.concatenate([mesh.tags["pos"][rc] for rc in ctrl])
    add = R("ch11.rod_dsa") if dsa is None else dsa
    rod = sum(add[g] * (ins["phi"][g * n:(g + 1) * n][cells] * V[cells]).sum() for g in (0, 1))
    prod = float((ins["F"] @ ins["phi"]).sum())
    p2 = out["phi"][n:] * V
    nsf2 = np.array([mesh.mats[k].nsf[1] for k in mesh.imat.ravel()])
    fuel = nsf2 > 0
    return dict(k=out["k"], k_in=ins["k"], w=1 / ins["k"] - 1 / out["k"],
                of_lost=rod / (prod / ins["k"]), of_made=rod / prod,
                nsf2=float((nsf2 * p2)[fuel].sum() / p2[fuel].sum()))


def everywhere(cmap, bu: str) -> tuple:
    """The same map with one burnup in every element."""
    def f(t):
        if t.startswith("C"):
            return "C" + bu
        return t if t in "WGT" else bu + ("h" if t.endswith("h") else "")
    return studies.remap(cmap, f)


def worth_cause():
    cm = cores.benchmark_map()
    base = rods_in_out(cm)
    less = rods_in_out(cm, lambda m: replace(m, nsf=tuple(0.9 * x for x in m.nsf)))
    lo, hi = 0.0, 0.05                       # extra thermal absorption, same k out
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        k = M.solve(changed(cores.build(cm), lambda m: M.add_absorption(m, (0.0, mid))), False)["k"]
        lo, hi = (mid, hi) if k > less["k"] else (lo, mid)
    more = rods_in_out(cm, lambda m: M.add_absorption(m, (0.0, lo)))
    fresh = rods_in_out(everywhere(cm, "0"))
    burned = rods_in_out(everywhere(cm, "45"))
    rows = [("as it is", base), ("production 10 % lower", less), ("more absorption in fuel", more),
            ("every element fresh", fresh), ("every element 45 % burned", burned)]
    r = Report()
    r.line("Four rods in the 2D model; one thing changed in the fuel at a time")
    r.table(["core", "k out", "k in", "worth", "rel."],
            [[n, e["k"], e["k_in"], e["w"], e["w"] / base["w"]] for n, e in rows],
            ["s", ".4f", ".4f", ".4f", ".3f"])
    r.kv("extra absorption used in row 3", lo, ".5f", "1/cm")
    r.line()
    r.table(["core", "% of lost", "% of made", "nuSf2", "W x nuSf2"],
            [[n, 100 * e["of_lost"], 100 * e["of_made"], e["nsf2"], e["w"] * e["nsf2"]]
             for n, e in rows], ["s", ".1f", ".1f", ".4f", ".5f"])
    r.line("absorbed in the rods, as % of all neutrons lost and of all made;")
    r.line("nuSf2: production per thermal flux, mean over the fuel (1/cm)")
    r.kv("fresh: worth expected from nuSf2 alone", base["w"] * base["nsf2"] / fresh["nsf2"], ".4f")
    r.line()
    r.line("strength of the absorber changed: what one missing rod costs")
    ctrl = cores.control_positions(cm)
    rows = []
    for f in (0.5, 0.8, 1.0, 1.2, 2.0):
        dsa = tuple(f * x for x in R("ch11.rod_dsa"))
        k0 = cores.solve(cm)["k"]
        w = {}
        for lab, rods in (("one", ctrl[:1]), ("three", ctrl[1:]), ("four", ctrl)):
            s = M.solve(cores.build(cm, frozenset(rods), 0.0, None, dsa), False)
            w[lab] = 1 / s["k"] - 1 / k0
        rows.append([f, w["four"], w["one"], 100 * (1 - w["three"] / w["four"]),
                     (w["four"] - w["three"]) / w["one"]])
    r.table(["absorber x", "W four", "W one", "lost %", "lost / W one"], rows,
            [".1f", ".4f", ".4f", ".1f", ".2f"])
    r.save("companion/ch15/expected/l_worthcause.txt")
    cause_fragment(base, less, more, fresh)


def cause_fragment(base, less, more, fresh):
    out = ["<!-- GENERATED by companion/ch15/causes.py; do not edit. -->\n\n",
           "| سوخت قلب | $k$، میله‌ها بیرون | ارزش چهار میله | نسبت |\n",
           "|:--|--:|--:|--:|\n"]
    for fa, e in (("همان قلب آغاز چرخه", base), ("تولید نوترون ده درصد کمتر", less),
                  ("جذب بیشتر در سوخت، با همان $k$", more), ("همه مجموعه‌ها تازه", fresh)):
        out.append(f"| {fa} | ${e['k']:.3f}$ | ${e['w']:.4f}$ | ${e['w'] / base['w']:.2f}$ |\n")
    out.append("\n: ارزش میله‌ها با **تولید** نوترون در سوخت عوض می‌شود، نه با کوچک شدن $k$: سطر دوم و سوم یک $k$ "
               "دارند. مدل دوبعدی دوگروهی، همان چهار میله، زنون تعادلی. قدر مطلق ارزش‌ها. نتیجه آموزشی، نه مقدار "
               "طراحی. {#tbl-ch15-cause}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-cause.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("".join(out))


def group_share():
    cm = cores.benchmark_map()
    ctrl = frozenset(cores.control_positions(cm))
    s0 = cores.solve(cm, adjoint=True)
    s1 = cores.solve(cm, ctrl)
    mesh, n, V = s0["mesh"], s0["mesh"].n, s0["mesh"].volumes()
    cells = np.concatenate([mesh.tags["pos"][rc] for rc in ctrl])
    dsa = R("ch11.rod_dsa")
    a = [dsa[g] * float((s1["phi"][g * n:(g + 1) * n][cells] * V[cells]).sum()) for g in (0, 1)]
    w = [dsa[g] * float((s0["phia"][g * n:(g + 1) * n][cells]
                         * s1["phi"][g * n:(g + 1) * n][cells] * V[cells]).sum()) for g in (0, 1)]
    den = float(s0["phia"] @ (s0["F"] @ s1["phi"]))
    imp = (w[1] / a[1]) / (w[0] / a[0])
    t, al = (R("hrr_control15.agincd_thermal_share_leu"),
             R("hrr_control15.absorption_shares_leu")["AgInCd"])
    f = 1 - sum(t.values()) / sum(al.values())
    r = Report()
    r.line("The blades of the 2D model, split by energy group (exact perturbation:")
    r.line("flux with the rods, importance without them)")
    r.kv("absorptions above the thermal group", 100 * a[0] / sum(a), ".0f", "%")
    r.kv("worth above the thermal group", 100 * w[0] / sum(w), ".0f", "%")
    r.kv("importance at the rods, thermal / fast", imp, ".2f")
    r.kv("sum of the two groups = bank worth", sum(w) / den, ".4f")
    r.line()
    r.line("the same importance ratio with the published shares of the blade")
    r.kv("absorptions above the thermal group", 100 * f, ".0f", "%")
    r.kv("worth above the thermal group", 100 * f / (f + (1 - f) * imp), ".0f", "%")
    r.save("companion/ch15/expected/l_groupshare.txt")


def target_limit():
    cm = cores.benchmark_map()
    s0 = cores.solve(cm)
    f0, seff = cores.trap_flux(s0), 0.0498     # Chapter 10's one-parameter balance
    first = R("ch15.trap_loads")[1]
    cost = lambda x: 1e5 * (1 / cores.solve(cm, frozenset(), x)["k"] - 1 / s0["k"])
    c = cost(first) / first * (1 + first / seff)
    r = Report()
    r.kv("calibrated at 0.005: C, C x Sigma_eff", f"{c:.4g} pcm cm, {c * seff:.0f} pcm")
    rows = [[x, cost(x), c * x / (1 + x / seff), cores.trap_flux(cores.solve(cm, frozenset(), x)) / f0]
            for x in R("ch15.trap_loads")[1:] + R("ch15.trap_loads_limit")]
    r.table(["load 1/cm", "full solution pcm", "formula pcm", "trap flux rel."], rows,
            ["g", ".0f", ".0f", ".4f"])
    r.save("companion/ch15/expected/l_targetlimit.txt")


def uniform():
    cm = cores.benchmark_map()
    bu = f"{studies.mean_burnup(cm):.1f}"
    u = everywhere(cm, bu)
    r = Report()
    r.line(f"benchmark shape, every element {bu} % burned: largest R x L")
    v = {}
    for n in (12, 16):
        e = cores.element_table(cores.solve(u, frozenset(), 0.0, n))
        rc, m = max(e.items(), key=lambda kv: kv[1]["rl"])
        v[n] = m["rl"]
        r.kv(f"{n} cells per pitch", f"{m['rl']:.3f} at r{rc[0] + 1}c{rc[1] + 1}")
    r.kv("linear to zero cell size", v[16] + (v[16] - v[12]) / (1 / 12 - 1 / 16) / 16, ".2f")
    r.save("companion/ch15/expected/l_uniform.txt")


def plates(cmap) -> float:
    return sum((cores.PLATES_CFE if t.startswith("C") else cores.PLATES_SFE)
               * cores.c11.token_width(t) for row in cores.split(cmap) for t in row if t not in "WGT")


def core_set() -> dict:
    o = R("ch15.core_options")
    return {"compact": tuple(o["compact"]), "benchmark": cores.benchmark_map(),
            "larger": tuple(o["larger"]),
            "graphite": ("G G G G G", "G 5 5 5 G", "5 C 25 C 5", "25 45 T 45 25",
                         "5 C 25 C 5", "G 5 5 5 G", "G G G G G"),
            "fresher": ("W G G G W", "W 5 5 5 W", "5 C 25 C 5", "25 45 T 45 25",
                        "5 C 25 C 5", "W 5 5 5 W", "W G G G W")}


def wall(rl: float, q: float, h_rel: float = 1.0) -> dict:
    """Hot-spot heat flux and the two terms of its wall temperature above the
    inlet (lesson f-heat) for a core of mean heat flux q (W/cm2)."""
    fz, fe = R("hrr.hcf_axial"), R("hrr.hcf_engineering")
    kv = "companion/ch13/expected/thermal_params.txt"
    h = read_kv(kv, "film coefficient h") * h_rel
    return dict(film=q * 1e4 * rl * fz * fe / h,
                water=read_kv(kv, "coolant rise inlet->outlet") * rl * fe / 2)


def inputs() -> dict:
    """Every input of the comparison of cores, by core."""
    from lessons_fghi import heat
    q0 = heat()[4]
    fr, out = studies.rate_factor(), {}
    for name, c in core_set().items():
        e = studies.evaluate(c)
        p = plates(c)
        out[name] = dict(e=e, plates=p, q=q0 * 551 / p, hot=e["rl"] * q0 * 551 / p, fr=fr)
    return out


def core_inputs():
    d = inputs()
    r = Report()
    r.line("inputs of the cycle length (step: every element 5 % more burned)")
    r.table(["core", "fresh U-235 g", "days step", "step pcm", "x f_r", "pcm/d", "W three"],
            [[n, v["e"]["u235_fresh"], v["e"]["days_step"], -1e5 * v["e"]["d_step"],
              -1e5 * v["e"]["d_step"] * v["fr"], 1e5 * v["e"]["rate"], -v["e"]["w3"]]
             for n, v in d.items()], ["s", ".0f", ".1f", ".0f", ".0f", ".1f", ".4f"])
    r.line()
    r.line("hot spot of each core: R x L times the mean heat flux of THAT core")
    r.table(["core", "plates", "mean W/cm2", "R x L", "product W/cm2", "trap/mean flux"],
            [[n, v["plates"], v["q"], v["e"]["rl"], v["hot"], v["e"]["trap"] / v["e"]["core"]]
             for n, v in d.items()], ["s", ".0f", ".1f", ".3f", ".1f", ".2f"])
    r.line()
    r.line("graphite in place of water at the edge: where does the power go?")
    rows = []
    for n in ("fresher", "graphite"):
        s = cores.solve(core_set()[n])
        e = cores.element_table(s)
        rim = [v for rc, v in e.items() if v["token"] == "5"]
        rest = [v for rc, v in e.items() if v["token"] != "5"]
        rows.append([n, s["k"], np.mean([v["radial"] for v in rim]), max(v["rl"] for v in rim),
                     np.mean([v["radial"] for v in rest]), max(v["rl"] for v in rest)])
    r.table(["core", "k", "F_R rim", "RxL rim", "F_R inner", "RxL inner"], rows,
            ["s", ".4f", ".3f", ".2f", ".3f", ".2f"])
    r.line()
    b, g = d["benchmark"], d["graphite"]
    r.kv("graphite core / benchmark, product", g["hot"] / b["hot"], ".2f")
    w0 = wall(b["e"]["rl"], b["q"])
    same = wall(g["e"]["rl"], g["q"])
    fast = wall(g["e"]["rl"], g["q"], (551 / g["plates"]) ** 0.8)
    for lab, w in (("same film coefficient", same), ("same total flow, h ~ v^0.8", fast)):
        r.kv(f"wall hotter by, {lab}", w["film"] + w["water"] - w0["film"] - w0["water"], ".1f", "K")
    r.line()
    r.line("one more turn of the loop by the slopes of the second turn")
    c, f = d["compact"], d["fresher"]
    bu = studies.mean_burnup(core_set()["compact"]) - studies.mean_burnup(core_set()["fresher"])
    sl = [(f["e"]["days"] - c["e"]["days"]) / bu, (f["e"]["rl"] - c["e"]["rl"]) / bu,
          (f["e"]["trap"] - c["e"]["trap"]) / b["e"]["trap"] / bu]
    r.kv("burnup taken off in turn two", bu, ".1f", "%")
    r.kv("per 1 % less burnup: days, R x L, trap", f"{sl[0]:.1f}, {sl[1]:.3f}, {sl[2]:+.3f}")
    for x in (0.7, -1.0):
        r.kv(f"graphite core with {-x:+.1f} % burnup",
             f"{g['e']['days'] + x * sl[0]:.1f} d, {g['e']['rl'] + x * sl[1]:.2f}, "
             f"{g['e']['trap'] / b['e']['trap'] + x * sl[2]:.2f}")
    r.line()
    lab = {x["lab"]: x["rho"] for x in laboratories.table()}
    r.line("cycle of the three cores with the k of another laboratory as reference, days")
    r.table(["laboratory", "compact", "benchmark", "larger"],
            [[n] + [(d[m]["e"]["rho_c"] + v - model.rho(R("hrr_anl.keff_leu_bol"))
                     - studies.reserve()) / d[m]["e"]["rate"]
                    for m in ("compact", "benchmark", "larger")] for n, v in lab.items()],
            ["s", ".0f", ".0f", ".0f"])
    ref = ["<!-- GENERATED by companion/ch15/causes.py; do not edit. -->\n\n",
           "| مرجع | $\\rho$ محک ([pcm]{.ltr}) | فشرده | محک | بزرگ‌تر |\n", "|:--|--:|--:|--:|--:|\n"]
    for n, what in (("EIR", "، کمترین"), ("ANL", "، مرجع فصل"), ("CEA", ""), ("JAERI", "، بیشترین")):
        days = [(d[m]["e"]["rho_c"] + lab[n] - model.rho(R("hrr_anl.keff_leu_bol"))
                 - studies.reserve()) / d[m]["e"]["rate"] for m in ("compact", "benchmark", "larger")]
        ref.append(f"| [{n}]{{.ltr}}{what} | ${1e5 * lab[n]:.0f}$ | "
                   + " | ".join(f"${x:.0f}$" for x in days) + " |\n")
    ref.append("\n: روزهای چرخه سه قلب با چهار محاسبه مرجع. ترتیب قلب‌ها یکی می‌ماند؛ تعداد روزها نه. "
               "آهنگ سوختن در همه ستون‌ها از [ANL]{.ltr} است. عدد منفی یعنی قلب گرم بحرانی نمی‌شود. "
               "نتیجه آموزشی، نه مقدار طراحی. {#tbl-ch15-refs}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-refs.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("".join(ref))
    r.save("companion/ch15/expected/l_inputs.txt")
    out = ["<!-- GENERATED by companion/ch15/causes.py; do not edit. -->\n\n",
           "| قلب | اورانیم ۲۳۵ تازه (گرم) | گام سوختگی (روز) | گام در مدل ([pcm]{.ltr}) | پس از ضرب در $f_r$ | "
           "آهنگ ([pcm]{.ltr} در روز) | $\\lvert W_{3,\\min}\\rvert$ |\n", "|:--|--:|--:|--:|--:|--:|--:|\n"]
    for n, fa in (("compact", "فشرده"), ("benchmark", "محک"), ("larger", "بزرگ‌تر")):
        v = d[n]
        e = v["e"]
        out.append(f"| {fa} | ${e['u235_fresh']:.0f}$ | ${e['days_step']:.1f}$ | ${-1e5 * e['d_step']:.0f}$ | "
                   f"${-1e5 * e['d_step'] * v['fr']:.0f}$ | ${1e5 * e['rate']:.1f}$ | ${-e['w3']:.4f}$ |\n")
    out.append("\n: ورودی‌های طول چرخه و حالت یک میله بیرون در سه قلب. آهنگ، ستون پنجم تقسیم بر ستون سوم است. "
               "ستون آخر کمترین ارزش سه میله است و در حساب «با یک میله بیرون» به کار می‌رود. مدل دوبعدی دوگروهی، نتیجه "
               "آموزشی، نه مقدار طراحی. {#tbl-ch15-core-inputs}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-inputs.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("".join(out))


def bank():
    t = R("hrr_control15.rod_positions_leu")
    tot = t["rel_out_pct"][0]
    r = Report()
    r.line("published positions of the bank (TECDOC-643 G-1 Tables 20, 21)")
    rows = [[w, h, rel / tot, rel / 100, rho / 100]
            for w, h, rel, rho in zip(t["withdrawn_pct"], t["tip_height_cm"], t["rel_out_pct"],
                                      t["rho_pct"])]
    r.table(["withdrawn %", "tip cm", "fraction", "worth left", "rho"], rows,
            [".0f", ".1f", ".3f", ".4f", "+.4f"])
    r.save("companion/ch15/expected/l_bank.txt")
    out = ["<!-- GENERATED by companion/ch15/causes.py; do not edit. -->\n\n",
           "| بانک، درصد بیرون | نوک میله از پایین سوخت (سانتی‌متر) | کسر ارزش در قلب | قدر مطلق ارزش مانده در قلب | $\\rho$ قلب |\n",
           "|--:|--:|--:|--:|--:|\n"]
    for w, h, f, left, rho in rows:
        out.append(f"| ${w:.0f}$ | ${h:.1f}$ | ${f:.3f}$ | ${left:.4f}$ | ${rho:+.4f}$ |\n")
    out.append("\n: قلب میان $67$ و $85$ درصد بیرون بحرانی می‌شود، چون علامت $\\rho$ آن‌جا عوض می‌شود. هشت جای "
               "بانک در محاسبه سه‌بعدی محک، قلب کم‌غنا، آغاز چرخه با زنون تعادلی [@iaea_tecdoc643v3]. کسر ارزش، "
               "ارزش مانده تقسیم بر ارزش کل بانک است. {#tbl-ch15-bank}\n")
    with open(os.path.join(ROOT, "chapters/15/_15-gen-bank.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("".join(out))


def main():
    for f in (bank, group_share, target_limit, uniform, core_inputs, worth_cause):
        f()


if __name__ == "__main__":
    main()
