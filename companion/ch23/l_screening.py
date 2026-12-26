"""Lessons sec-ch23-i-properties and sec-ch23-i-screening, WE 23-3: linear
sensitivities of the computed temperatures, the combined uncertainty
(eq-ch23-uT) and the screening indicator against material property
temperatures (eq-ch23-margin). Writes the generated table of WE 23-3.

    python companion/ch23/l_screening.py
"""
import contextlib
import io
import math
import os

from common import ROOT, Report, data, model, prop, save, t23
import capsule
from l_source import sources

FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")


def sensitivities(name: str, src: dict, gas: str = "He") -> dict:
    """dT/d(ln x) by central differences of +-5 % for each uncertain input,
    for the centre, the gap-side wall and the water-side wall temperatures."""
    base = capsule.chain(name, src=src, gas=gas)
    u = t23("uncertainty")
    eps = 0.05
    out = {"base": base, "S": {}, "u": {}}

    def run(**kw):
        return capsule.chain(name, src=src, gas=gas, **kw)

    def scaled_src(factor_q=1.0, factor_k=1.0):
        s2 = {"targets": dict(src["targets"]), "wall": dict(src["wall"])}
        d = dict(src["targets"][name])
        d["q"] = d["q"] * factor_q
        s2["targets"][name] = d
        s2["wall"]["q3"] = src["wall"]["q3"] * factor_q
        return s2

    keys = ("t_c", "t_wi", "t_wo")
    # gamma heating (scales target and wall source together)
    p = capsule.chain(name, src=scaled_src(1 + eps), gas=gas)
    m = capsule.chain(name, src=scaled_src(1 - eps), gas=gas)
    out["S"]["q"] = {k: (p[k] - m[k]) / (2 * eps) for k in keys}
    out["u"]["q"] = u["q_rel"]
    # gap conductance
    p = run(hgap_scale=1 + eps)
    m = run(hgap_scale=1 - eps)
    out["S"]["hgap"] = {k: (p[k] - m[k]) / (2 * eps) for k in keys}
    out["u"]["hgap"] = u["hgap_rel"]
    # convection coefficient
    p = run(h_scale=1 + eps)
    m = run(h_scale=1 - eps)
    out["S"]["h"] = {k: (p[k] - m[k]) / (2 * eps) for k in keys}
    out["u"]["h"] = u["h_conv_rel"]
    # target conductivity: centre rise scales as 1/kappa
    dt_int = base["t_c"] - base["t_s"]
    out["S"]["kappa"] = {"t_c": -dt_int, "t_wi": 0.0, "t_wo": 0.0}
    out["u"]["kappa"] = u["kappa_target_rel"]
    # coolant temperature (absolute, 1 K -> 1 K)
    out["S"]["tb"] = {k: 1.0 for k in keys}
    out["u"]["tb"] = u["t_bulk_K"]
    out["uT"] = {k: model.linear_uncertainty([out["S"][i][k] for i in out["S"]],
                                             [out["u"][i] for i in out["S"]]) for k in keys}
    return out


PROPS = {"TeO2": ("melting_C", "ذوب $\\mathrm{TeO_2}$"), "MoO3": ("melting_C", "ذوب $\\mathrm{MoO_3}$"),
         "Lu2O3": ("melting_C", "ذوب $\\mathrm{Lu_2O_3}$"), "Cu": ("melting_C", "ذوب مس")}


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    rep = Report()
    s = sensitivities("TeO2", src)
    rep.line("Sensitivities of the TeO2 capsule temperatures, dT/d(ln x), K")
    rows = [[k, s["S"][k]["t_c"], s["S"][k]["t_wi"], s["S"][k]["t_wo"], s["u"][k]] for k in s["S"]]
    rep.table(["input", "centre", "wall in", "wall out", "u (1 sd)"], rows,
              ["", ".2f", ".3f", ".3f", ".2f"])
    rep.line("(tb row: K per K; its u is in K)")
    rep.kv("u_T centre", s["uT"]["t_c"], ".2f", "K")
    rep.kv("u_T wall, water side", s["uT"]["t_wo"], ".3f", "K")
    rep.line()
    rep.line("Nonlinearity: full chain at scaled heating against the linear estimate")
    b0 = s["base"]["t_c"]
    for f in (0.6, 1.4):
        s2 = {"targets": dict(src["targets"]), "wall": dict(src["wall"])}
        d = dict(src["targets"]["TeO2"])
        d["q"] = d["q"] * f
        s2["targets"]["TeO2"] = d
        s2["wall"]["q3"] = src["wall"]["q3"] * f
        full = capsule.chain("TeO2", src=s2)["t_c"]
        rep.kv(f"q x {f:.1f}: full chain T_c", full, ".1f", "C")
        rep.kv(f"q x {f:.1f}: linear b0 + S_q ln(f)", b0 + s["S"]["q"]["t_c"] * math.log(f), ".1f", "C")
        rep.kv(f"q x {f:.1f}: proportional T_b + f rise", s["base"]["t_b"] + f * (b0 - s["base"]["t_b"]),
               ".1f", "C")
        rep.kv(f"q x {f:.1f}: linear b0 + S_q (f - 1), the form of u_T", b0 + s["S"]["q"]["t_c"] * (f - 1),
               ".1f", "C")
    rep.line("Nonlinearity in kappa: inner drop scales as 1/kappa")
    d_in = -s["S"]["kappa"]["t_c"]
    for f in (0.75, 1.25):
        rep.kv(f"kappa x {f:.2f}: change of the inner drop, 1/kappa", d_in * (1 / f - 1), "+.1f", "K")
        rep.kv(f"kappa x {f:.2f}: linear S_kappa (f - 1)", s["S"]["kappa"]["t_c"] * (f - 1), "+.1f", "K")
    save(rep, "l_sens")
    rep = Report()
    rep.line("Screening: property temperature minus computed, in units of u_T")
    rows, gen = [], []
    t_sat = float(data.reg("water13.t_sat_C"))
    sol = prop("Al6061", "solidus_C")
    aging = min(float(x) for x in data.nuclear()["data_ch23"]["materials"]["Al6061"]["aging_C"]["value"])
    for gas in ("He", "Ar"):
        for name in ("TeO2", "MoO3", "Lu2O3", "Cu"):
            ss = sensitivities(name, src, gas) if (gas == "He" or name in ("TeO2", "MoO3")) else None
            if ss is None:
                continue
            b = ss["base"]
            tp = prop(name, PROPS[name][0])
            m, z = model.screening_margin(tp, b["t_c"], ss["uT"]["t_c"])
            rows.append([f"{name} {gas}", "centre", b["t_c"], ss["uT"]["t_c"], tp, m, z])
            gen.append((name, gas, "مرکز هدف", b["t_c"], ss["uT"]["t_c"], PROPS[name][1], tp, m, z))
            if name == "TeO2":
                m2, z2 = model.screening_margin(aging, b["t_wi"], ss["uT"]["t_wi"])
                rows.append([f"{name} {gas}", "Al wall", b["t_wi"], ss["uT"]["t_wi"], aging, m2, z2])
                gen.append((name, gas, "دیواره آلومینیمی", b["t_wi"], ss["uT"]["t_wi"],
                            "دمای پیرسازی آلیاژ", aging, m2, z2))
                m3, z3 = model.screening_margin(t_sat, b["t_wo"], ss["uT"]["t_wo"])
                rows.append([f"{name} {gas}", "wall/water", b["t_wo"], ss["uT"]["t_wo"], t_sat, m3, z3])
                gen.append((name, gas, "سطح بیرونی دیواره", b["t_wo"], ss["uT"]["t_wo"],
                            "دمای اشباع آب", t_sat, m3, z3))
    rep.table(["case", "where", "T C", "u_T K", "T_prop C", "distance K", "z_T"], rows,
              ["", "", ".1f", ".2f", ".1f", ".1f", ".1f"])
    rep.kv("Al 6061 solidus (for reference)", sol, ".0f", "C")
    save(rep, "l_screening")
    with open(os.path.join(ROOT, "diagrams", "data", "ch23-tornado.csv"), "w", encoding="utf-8") as fh:
        fh.write("k,du\n")
        for i, k in enumerate(("q", "kappa", "hgap", "tb", "h")):
            fh.write(f"{i},{abs(s['S'][k]['t_c']) * s['u'][k]:.4g}\n")
    lines = ["<!-- GENERATED by companion/ch23/l_screening.py; do not edit. -->", "",
             "| هدف و گاز | نقطه | دمای محاسبه‌شده | $u_T$ | دمای مرجع ماده | مقدار آن | فاصله | $z_T$ |",
             "|-----|------|---:|---:|----------|---:|---:|---:|"]
    for name, gas, where, t, u, pname, tp, m, z in gen:
        lines.append(f"| [{name}, {gas}]{{.ltr}} | {where} | ${t:.1f}$ | ${u:.1f}$ | {pname} | ${tp:.1f}$ | ${m:.1f}$ | ${z:.1f}$ |")
    lines += ["", ": جدول غربالگری کپسول‌های آموزشی در مرکز تله (میانه ارتفاع قلب). دماها به درجه سلسیوس و فاصله‌ها به کلوین؛ "
              "$u_T$ عدم قطعیت استاندارد دمای محاسبه‌شده از عدم قطعیت‌های آموزشی ورودی‌ها. «دمای مرجع ماده» ویژگی ماده است، نه حد مجاز. "
              "نتیجه آموزشی است، نه مقدار طراحی. {#tbl-ch23-screening}", ""]
    path = os.path.join(ROOT, "chapters", "23", "_23-gen-screening.qmd")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))


if __name__ == "__main__":
    main()
