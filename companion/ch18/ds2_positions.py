"""DS-II task 2: flux and spectrum at the irradiation positions of the HRR.

Gathers, by name, what the owner chapters computed:
  Ch 10 trap-flux hand-over (ANL benchmark fluxes, model ratios, phi_th);
  Ch 10 position table of the equivalent cylinder (spectral index phi1/phi2);
  Ch 6 positions (A-100: the trap f = 23 is the book's Monte Carlo mean over
       the water-filled trap) and Hogdahl rates per atom, Lu-176 with
       the Westcott g at the benchmark inlet temperature (D-061);
  Ch 11 relative flux, importance, target worth and production merit;
  Ch 18 synthetic gold-pair measurement at the in-core position;
  Ch 17 l_chain: the Lu-177 activity of a one-week irradiation in the trap
       and its standard uncertainty (the chapter's final answer; the 8.89 % of
       its Example 17-2 is a first guess and is not used here).
The only new arithmetic: the Hogdahl rates at all four teaching positions
(Ch 6 printed two), shares and ratios.

Writes expected/ds2_positions.txt and chapters/18/_18-gen-ds2-positions.qmd.
"""
from __future__ import annotations

import os

from ds2_lib import (R, ROOT, Report, load, read_kv, read_row, ltr, sci,
                     write_fragment)

POSITIONS = ("flux trap", "in-core", "graphite reflector", "pneumatic")
NAMES_FA = {"flux trap": "تله شار، میانگین حجم آن",
            "in-core": "درون قلب، میانگین ناحیه سوخت",
            "graphite reflector": "بازتابنده گرافیت (ج)", "pneumatic": "جایگاه پنوماتیک (ج)"}


def trap() -> dict:
    h = load(10, "handover").load()
    d = {k: h[k] for k in (
        "anl.bol.phi2.trap_vol_avg.axial_avg", "anl.bol.phi2.trap_centre.midplane",
        "anl.bol.phi2.trap_centre.axial_avg", "anl.bol.phi2.fuel_avg.axial_avg",
        "anl.eol.phi2.trap_vol_avg.axial_avg", "anl.eol.phi2.trap_centre.midplane",
        "anl.bol.phi_th.trap_vol_avg.axial_avg", "anl.bol.phi_th.fuel_avg.axial_avg",
        "anl.bol.trap_centre/fuel_avg", "anl.bol.trap_vol_avg/fuel_avg",
        "model.fresh.trap_centre/fuel_avg", "model.bol_interp.trap_centre/fuel_avg",
        "axial_avg/midplane")}
    d["ch11.trap_centre/fuel_avg"] = float(
        read_row(11, "we12_crosscheck", "trap centre/fuel avg")[1])
    d["phi_th/phi2 trap"] = (d["anl.bol.phi_th.trap_vol_avg.axial_avg"]
                             / d["anl.bol.phi2.trap_vol_avg.axial_avg"])
    d["activation trap/core"] = (d["anl.bol.phi_th.trap_vol_avg.axial_avg"]
                                 / d["anl.bol.phi_th.fuel_avg.axial_avg"])
    d["eol/bol trap avg"] = (d["anl.eol.phi2.trap_vol_avg.axial_avg"]
                             / d["anl.bol.phi2.trap_vol_avg.axial_avg"])
    d["eol/bol centre"] = (d["anl.eol.phi2.trap_centre.midplane"]
                           / d["anl.bol.phi2.trap_centre.midplane"])
    return d


def spectral_index() -> list:
    rows = load(10, "we12_positions").solve()[0]
    return [(name, float(p1), float(p2), float(p1) / float(p2))
            for name, p1, p2, _ in rows]


# Rule 3 (one value per quantity): trap and in-core take the unrounded phi_th
# of Chapter 10's trap-flux hand-over (the ANL group fluxes converted with
# Chapter 6's spectrum), not the rounded 1.6e14 / 3.1e13 of A-100. The trap f
# is A-100's (23, computed, the mean over the water-filled trap); the in-core f
# is Chapter 6's unrounded value.
_H10 = load(10, "handover").load()
OWNER = {
    "flux trap": {"phi_th": _H10["anl.bol.phi_th.trap_vol_avg.axial_avg"]},
    "in-core": {"phi_th": _H10["anl.bol.phi_th.fuel_avg.axial_avg"],
                "f": read_kv(6, "lesson_benchmark", "core: f = phi_th / phi_epi")},
}
# A-100's note: f is about 35 at the trap centre and about 13 at the corner
# beside the fuel (the book's Monte Carlo); used only to show the spread.
F_CENTRE = 35.0


# [start: rates]
def teaching_rates():
    w3 = load(6, "we3_hogdahl")          # Chapter 6 owns the Hogdahl rates
    inp, m = w3.inp, w3.m
    t_k = inp.reg("hrr.inlet_temperature") + 273.15
    g_lu = w3.lu176_g(t_k)               # Westcott g of Lu-176 (D-061)
    rows = []
    for p in POSITIONS:
        pos = dict(inp.position(p))
        pos.update(OWNER.get(p, {}))     # unrounded owner values (Ch 6)
        phi_e = pos["phi_th"] / pos["f"]
        out = [p, pos["phi_th"], pos["f"], phi_e]
        for nuc, g in (("Lu-176", g_lu), ("Mo-98", 1.0)):
            s0, i0 = inp.xs(nuc, "sigma_g"), inp.xs(nuc, "I_g")
            rate = m.hogdahl_rate(g * s0, i0, pos["phi_th"], phi_e)
            epi = i0 * phi_e * m.BARN / rate
            out += [rate, epi]
        rows.append(out)
    return t_k, g_lu, rows
# [end: rates]


def relative_ch11() -> list:
    rows = []
    for p in ("P1", "P2", "P3", "P4", "P5"):
        c = read_row(11, "we7_positions", p)
        rows.append([p, float(c[1]), float(c[2]), float(c[3]), float(c[6])])
    phi1, per1 = rows[0][1], rows[0][4]
    return [[p, phi / phi1, imp, lu, per / per1] for p, phi, imp, lu, per in rows]


def measured_incore() -> dict:
    return {
        "phi_th": read_kv(18, "we1_gold", "phi_th = (r_bare - r_Cd) / sigma0"),
        "phi_epi": read_kv(18, "we1_gold", "phi_epi = r_Cd / I0"),
        "f": read_kv(18, "we1_gold", "f = phi_th / phi_epi"),
        "true_phi_th": read_kv(18, "we1_gold", "true phi_th, phi_epi of the record"),
        "true_phi_epi": read_kv(18, "we1_gold", "true phi_th, phi_epi of the record", 1),
        "u_phi_th": read_kv(18, "we10_budget", "u_rel phi_th"),
        "u_f": read_kv(18, "we10_budget", "u_rel f"),
    }


def lu177_trap() -> dict:
    """Chapter 17's final answer: the only place this studio reads it."""
    return {"A_mg": read_kv(17, "l_chain", "A before, after (TBq/mg)", 1),
            "u": read_kv(17, "l_chain", "u(A) (%), u(A) (TBq/mg)"),
            "lo": read_kv(17, "l_chain", "A -+ 1.96 u (TBq/mg)"),
            "hi": read_kv(17, "l_chain", "A -+ 1.96 u (TBq/mg)", 1),
            "method": read_kv(17, "l_chain", "  method",
                              after="share of the variance of A"),
            "lu_data": read_kv(17, "l_chain", "  lutetium data",
                               after="share of the variance of A"),
            "u_flux": read_kv(17, "l_chain", "u(flux) (%)")}


def book_mc() -> dict:
    """The book's Monte Carlo of this core (research/ch17-montecarlo, the run
    Chapter 17 uses): spectrum of the trap and centre/fuel ratio. `fm` is
    n_th v0 over the epithermal flux per unit lethargy, mean over the trap."""
    path = os.path.join(ROOT, "research", "ch17-montecarlo", "results-table.txt")
    with open(path, encoding="utf-8") as fh:
        rows = {c[0]: c for c in (line.split() for line in fh) if c}
    return {"f": float(rows["fm"][1]), "ratio": float(rows["c_f"][1]),
            "ratio_se": float(rows["c_f"][1]) * float(rows["c_f"][2]) / 100}


def centre_effect(rates: list) -> dict:
    """Trap rates with the trap-centre f in place of the trap mean, the
    thermal flux kept: R = thermal part + epithermal part x f_mean/f_centre."""
    r = rates[0]
    out = {}
    for name, rate, epi in (("lu", r[4], r[5]), ("mo", r[6], r[7])):
        out[name] = 1.0 - epi + epi * r[2] / F_CENTRE
    return out


def foil_ratio() -> dict:
    """phi_th / phi_2 at the trap centre (f about 35) and in the fuel, with
    Chapter 6's conversion of a group flux; a foil traverse gives phi_th, so
    the published centre/fuel phi_2 ratios are multiplied by their quotient."""
    lb = load(6, "lesson_benchmark")
    e_lo, _ = lb.inp.reg("spectra06.anl_bounds_eV")
    t = lb.inp.reg("hrr.water_temperature_benchmark") + 273.15
    t0, mult = lb.inp.conv("T0_K"), lb.inp.reg("spectra06.joining_kT")
    centre = lb.m.thermal_from_group_given_f(1.0, F_CENTRE, e_lo, t, mult, t0)
    fuel = (_H10["anl.bol.phi_th.fuel_avg.axial_avg"]
            / _H10["anl.bol.phi2.fuel_avg.axial_avg"])
    key = "published centre/fuel: CNEA, ANL, EIR"
    pub = [read_kv(11, "we5_hrr_model", key, i) for i in range(3)]
    return dict(centre=centre, fuel=fuel, factor=centre / fuel,
                lo=min(pub), hi=max(pub))


def solve() -> dict:
    t_k, g_lu, rates = teaching_rates()
    mc = book_mc()
    f = R("hrr_anl.flux_leu_bol")
    return dict(trap=trap(), index=spectral_index(), t_k=t_k, g_lu=g_lu,
                anl_index=f[2] / f[3], anl_fast=f[2], anl_th=f[3],
                trap_maxw=read_kv(6, "lesson_benchmark", "trap: n v0"),
                rates=rates, rel=relative_ch11(), meas=measured_incore(),
                lu177=lu177_trap(), mc=mc, spec=centre_effect(rates),
                foil=foil_ratio())


def fragment(d: dict) -> str:
    out = ["<!-- GENERATED by companion/ch18/ds2_positions.py; do not edit.\n"
           "     Positions: A-100 (Chapter 6); rates: Chapter 6 WE 6-3 "
           "method. -->\n\n",
           "| جایگاه | $\\phi_\\mathrm{th}$ | $f$ "
           "| آهنگ گیراندازی $^{176}\\mathrm{Lu}$ | آهنگ گیراندازی $^{98}\\mathrm{Mo}$ "
           "| سهم اپی‌ترمال $^{98}\\mathrm{Mo}$ |\n",
           "|:-----------|:------|--:|:------|:------|---:|\n"]
    for p, phi, f, _, r_lu, _, r_mo, e_mo in d["rates"]:
        out.append(f"| {NAMES_FA[p]} | {sci(phi, 3 if p in OWNER else 1)} | ${f:.3g}$ "
                   f"| {sci(r_lu, 2)} | {sci(r_mo, 2)} | ${100 * e_mo:.0f}$ درصد |\n")
    out.append("\n: چهار جایگاه تابش در آغاز چرخه، ده مگاوات. شار حرارتی $n_\\mathrm{th}v_0$ به "
               "[cm⁻² s⁻¹]{.ltr} و آهنگ‌ها برای هر اتم هدف به [s⁻¹]{.ltr}، با دمای آب $38$ درجه. "
               "دو شار اول از محاسبه [ANL]{.ltr} تبدیل شده‌اند (م)؛ $f$ تله شار میانگین حجم تله پر از "
               "آب در مونت‌کارلوی کتاب است (م)؛ همه عددهای دو جایگاه آخر فرض آموزشی‌اند (ج). "
               "نتیجه آموزشی — مقدار طراحی نیست. {#tbl-ch18-ds2-positions}\n")
    return "".join(out)


def main():
    d = solve()
    t, r = d["trap"], Report()
    r.line("DS-II task 2: flux and spectrum at the irradiation positions")
    r.line()
    r.line("(a) Trap and core, ANL benchmark (Ch 10 hand-over, 10 MW, BOL)")
    r.kv("phi2 trap volume average", t["anl.bol.phi2.trap_vol_avg.axial_avg"], ".4e")
    r.kv("phi2 trap centre, midplane", t["anl.bol.phi2.trap_centre.midplane"], ".4e")
    r.kv("phi2 trap centre, axial average", t["anl.bol.phi2.trap_centre.axial_avg"], ".4e")
    r.kv("phi2 fuel-region average", t["anl.bol.phi2.fuel_avg.axial_avg"], ".4e")
    r.kv("phi_th trap average (n_th v0)", t["anl.bol.phi_th.trap_vol_avg.axial_avg"], ".4e")
    r.kv("phi_th core average (n_th v0)", t["anl.bol.phi_th.fuel_avg.axial_avg"], ".4e")
    f_trap = d["rates"][0][2]
    r.kv(f"phi_th / phi2 in the trap (f = {f_trap:g})", t["phi_th/phi2 trap"], ".4f")
    r.kv("trap phi_th, whole group Maxwellian", d["trap_maxw"], ".4e")
    r.kv(f"  relative to the f = {f_trap:g} value", d["trap_maxw"]
         / t["anl.bol.phi_th.trap_vol_avg.axial_avg"] - 1, "+.3f")
    r.kv("activation ratio trap/core phi_th", t["activation trap/core"], ".3f")
    r.kv("phi2 ratio trap avg / core", t["anl.bol.trap_vol_avg/fuel_avg"], ".3f")
    r.kv("EOL/BOL trap average phi2", t["eol/bol trap avg"], ".4f")
    r.kv("EOL/BOL trap centre phi2", t["eol/bol centre"], ".4f")
    r.kv("axial average / midplane", t["axial_avg/midplane"], ".4f")
    r.line()
    r.line("trap centre / fuel average phi2, three models and the reference")
    r.table(["source", "ratio", "vs ANL"],
            [[s, t[k], t[k] / t["anl.bol.trap_centre/fuel_avg"] - 1.0] for s, k in (
                ("ANL x-y diffusion, BOL", "anl.bol.trap_centre/fuel_avg"),
                ("Ch 10 1-D, fresh fuel", "model.fresh.trap_centre/fuel_avg"),
                ("Ch 10 1-D, BOL interpolated", "model.bol_interp.trap_centre/fuel_avg"),
                ("Ch 11 2-D, BOL map", "ch11.trap_centre/fuel_avg"))],
            ["s", ".3f", "+.3f"])
    r.line()
    r.line("(b) Spectral index phi1/phi2, Ch 10 equivalent cylinder (fresh)")
    r.table(["position", "phi1/phi2b", "phi2/phi2b", "phi1/phi2"],
            [[n, a, b, c] for n, a, b, c in d["index"]], ["s", ".3f", ".3f", ".3f"])
    r.line("ANL BOL core average (TECDOC-233 Table 11):")
    r.kv("fast > 0.625 eV, thermal group", f"{d['anl_fast']:.4e}, {d['anl_th']:.4e}")
    r.kv("ANL BOL fuel-average phi1/phi2", d["anl_index"], ".3f")
    r.kv("Ch 10 fresh-model fuel average / ANL", d["index"][3][3] / d["anl_index"], ".3f")
    r.line()
    r.line("(c) Teaching positions (Ch 6), Hogdahl rate per atom")
    rl = {x[0]: x for x in d["rates"]}
    rl0 = {k: v[4] for k, v in rl.items()}
    r.kv("moderator temperature", d["t_k"], ".2f", "K")
    r.kv("Westcott g of Lu-176 at it", d["g_lu"], ".4f")
    r.table(["position", "phi_th", "f", "R Lu-176", "epi Lu", "R Mo-98", "epi Mo"],
            [[p, a, b, e, f_, g, h] for p, a, b, _, e, f_, g, h in d["rates"]],
            ["s", ".4e", "g", ".3e", ".3f", ".3e", ".3f"])
    r.line("R per target atom, 1/s; epi = epithermal share of R; all at the")
    r.line("benchmark inlet temperature; trap and in-core phi_th unrounded (Ch 10")
    r.line("hand-over), trap f of A-100, core f of Ch 6 lesson_benchmark;")
    r.line("reflector and pneumatic teaching values")
    r.kv("trap rate / Ch 6 rounded-flux rate", rl0["flux trap"]
         / float(read_row(6, "we3_hogdahl", "flux trap")[5]), ".4f")
    rl = {x[0]: x for x in d["rates"]}
    r.kv("Lu-176 rate trap / in-core", rl["flux trap"][4] / rl["in-core"][4], ".3f")
    r.kv("Mo-98 rate trap / in-core", rl["flux trap"][6] / rl["in-core"][6], ".3f")
    r.line("Ch 8 WE 8-8 shares at the same positions (tabulated g of the data):")
    r.table(["position", "Mo-98", "Lu-176"],
            [[p, *(read_row(8, "we8_positions", p)[i] for i in (2, 4))]
             for p in POSITIONS], ["s", "s", "s"])
    r.line()
    r.line("(d) Ch 11 2-D model, relative to P1 (trap centre), BOL midplane")
    r.table(["pos", "phi2 rel", "phi2+ rel", "Lu pcm", "merit rel"],
            d["rel"], ["s", ".3f", ".3f", ".3f", ".2f"])
    r.line()
    m = d["meas"]
    r.line("(e) In-core gold pair, synthetic record (Ch 18 WE 18-1, 18-10)")
    r.kv("phi_th measured", m["phi_th"], ".4e")
    r.kv("phi_epi measured", m["phi_epi"], ".4e")
    r.kv("f measured", m["f"], ".3f")
    r.kv("phi_th the record was built with", m["true_phi_th"], ".4e")
    r.kv("u_rel phi_th, u_rel f", f"{m['u_phi_th']:.2f}, {m['u_f']:.2f}", "", "%")
    f_true = m["true_phi_th"] / m["true_phi_epi"]
    r.kv("f the record was built with", f_true, ".3f")
    r.kv("measured f / built-in f", m["f"] / f_true, ".4f")
    r.kv("measured f / Ch 6 unrounded core f", m["f"] / rl["in-core"][2], ".4f")
    r.line()
    lu = d["lu177"]
    r.line("(f) Lu-177 in the trap, one week (Ch 17 l_chain, final answer)")
    r.kv("A_EOB per mg Lu-176", lu["A_mg"], ".4f", "TBq")
    r.kv("standard uncertainty; of the flux", f"{lu['u']:.2f}, {lu['u_flux']:.2f}", "", "%")
    r.kv("95 % interval", f"{lu['lo']:.4f}, {lu['hi']:.4f}", "", "TBq")
    r.kv("largest parts of the variance: method, Lu data",
         f"{lu['method']:.3f}, {lu['lu_data']:.3f}")
    r.line()
    mc, sp = d["mc"], d["spec"]
    r.line("(g) The book's Monte Carlo of this core (research/ch17-montecarlo)")
    fo = d["foil"]
    r.kv("f, mean over the trap, 1/E tail kept", mc["f"], ".0f")
    r.kv("trap centre / fuel", f"{mc['ratio']:.2f} +- {mc['ratio_se']:.2f}")
    r.kv(f"Lu-176 rate with f = {F_CENTRE:g} / with {f_trap:g}", sp["lu"], ".4f")
    r.kv(f"Mo-98 rate with f = {F_CENTRE:g} / with {f_trap:g}", sp["mo"], ".4f")
    r.kv(f"phi_th / phi2, trap centre (f = {F_CENTRE:g})", fo["centre"], ".4f")
    r.kv("phi_th / phi2, fuel average", fo["fuel"], ".4f")
    r.kv("foil (phi_th) ratio / phi2 ratio", fo["factor"], ".4f")
    r.kv("published centre/fuel phi2, min, max", f"{fo['lo']:.2f}, {fo['hi']:.2f}")
    r.kv("the same range for a foil traverse",
         f"{fo['lo'] * fo['factor']:.2f}, {fo['hi'] * fo['factor']:.2f}")
    r.line("(end)")
    r.save("companion/ch18/expected/ds2_positions.txt")
    write_fragment("chapters/18/_18-gen-ds2-positions.qmd", fragment(d))


if __name__ == "__main__":
    main()
