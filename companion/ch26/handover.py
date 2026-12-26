"""Chapter 26 hand-over (read by name by Chapters 18, 31 with studio IV, and 32).

Dotted keys, each {value, unit, note, tag, source, retrieved} (D-929; the tag is
authored per value, never inferred) like companion/ch10/expected/trap_flux_handover.json:
  shield.<body>.G_th | G_epi_trap | G_total_trap   self-shielding factors
        (shielded/thin capture per atom; flux of the position, see note)
  target.<Lu|Te|Cu>.G_th | F_inc | S | array4      shielding of the Ch 25 targets
        (F_inc = incident flux at the body over the undisturbed flux, 1/(1 + P r))
  position.<name>.phi_th | phi2 | f                inventory (read from Ch 10/6)
  capacity.<iso>.per_capsule_GBq | per_cycle_GBq   per-cycle isotope capacity
  capacity.place_2x2.this_model | anl_peak         flux at a 2 x 2 place over the trap mean
        (NOT contained in the capacity: the capacity stands on the trap mean flux)
  demand.<name>.GBq_per_cycle | share_of_trap      demand against capacity
Writes expected/handover.json and expected/handover.txt.
Use: import handover; handover.load()["shield.Au foil 25 um.G_th"]
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import os

from common import COMP, F_CORE, F_TRAP, Report, data, model, save, t26
import l_capacity
import l_positions
import l_resonance as res
import l_thermal

import re


def slug(t: str) -> str:
    """Dotted-key safe name: Au foil 25 um -> Au_foil_25_um."""
    return re.sub(r"[^A-Za-z0-9-]+", "_", t).strip("_")


JSON = os.path.join(COMP, "ch26", "expected", "handover.json")


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return {k: v["value"] for k, v in json.load(fh).items()}


RETRIEVED = "2026-12-23"


def build() -> dict:
    out: dict = {}

    def put(key, value, unit, note, *, tag, source="Chapter 26 model"):
        assert tag in ("b", "c", "m"), (key, tag)
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    bd = l_thermal.bodies()
    cache: dict = {}
    for nm, v in bd.items():
        gth = model.g_thermal_maxwell(v["shape"], v["size"], v["sa"], v["ss"], 311.15)
        base_note = ("phi_th-type factor: shielded/thin thermal capture per atom, Maxwellian 38 C, "
                     "scattering by the escape closure; measured at the body, flux = incident isotropic")
        # a result of the program (tag m); the assumptions it rests on are named in the note
        body_c = (f"inputs (tag c): the body as the book chose it ({nm}; for Lu the pellet relative density "
                  f"{float(t26('bodies')['lu_rel_density']):g} and the enrichment of the name), Maxwellian temperature 38 C; cross sections are evaluated data (tag a)"
                  if v["nuc"] == "Lu-176" else
                  f"inputs (tag c): the body as the book chose it ({nm}), Maxwellian temperature 38 C; cross sections are evaluated data (tag a)")
        if v["nuc"] == "Lu-176":
            # Lu-176 is NOT 1/v: the thermal part comes from the energy-dependent lump integral
            q0 = res.body_rates(v, "trap", cache)
            put(f"shield.{slug(nm)}.G_th", q0["th_shd"] / q0["th_thin"], "-",
                "thermal part (below 0.5 eV) of the energy-dependent lump integral on the trap spectrum, "
                "Lu-176 0.142 eV level included (g = 1.828); Sigma_a = "
                f"{v['sa']:.5f} /cm summed over Lu-176, Lu-175 and O (Lu-175 share {100 * v['share_other']:.1f} % "
                "of the absorption at 2200 m/s, continued as 1/v); " + base_note + "; " + body_c, tag="m")
            put(f"shield.{slug(nm)}.G_th_1v_comparison_only", gth, "-",
                "WARNING: 1/v Maxwell value, WRONG for Lu-176 (it overstates G); "
                "kept only to show the error, never use it for Lu-176 (D-260); " + body_c, tag="m")
        else:
            put(f"shield.{slug(nm)}.G_th", gth, "-", base_note + "; " + body_c, tag="m")
        for pos in ("trap", "in-core"):
            if v["nuc"] == "Cu-63":
                continue          # no resonance parameters stored for Cu
            q = res.body_rates(v, pos, cache)
            lim = ("; LIMITATION (open item): Lu-175's own resonances (I0 620 b, no parameters stored) are NOT modelled, "
                   "so this is the shielding of Lu-176's capture with Lu-175 as a 1/v absorber only" if "share_other" in v else "")
            sp_c = (f"; inputs (tag c): the body as the book chose it ({nm}) and the Chapter 6 teaching spectrum "
                    f"at the {pos} (phi_th and f = {F_TRAP if pos == 'trap' else F_CORE:g} of the position WITHOUT a target); cross sections and resonance parameters are evaluated data (tag a)")
            put(f"shield.{slug(nm)}.G_epi_{pos}", q["ep_shd"] / q["ep_thin"], "-",
                f"resonance part above 0.5 eV, lump integral, Ch 6 composite spectrum at the {pos}" + sp_c + lim,
                tag="m")
            put(f"shield.{slug(nm)}.G_total_{pos}", (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"]), "-",
                f"all captures per atom, shielded/thin, {pos} spectrum (f {F_TRAP:g} trap, {F_CORE:g} in-core)" + sp_c + lim, tag="m")
    CAPS = {"Lu": ("10 mg of lutetium as a Lu2O3 cylinder, 60 % Lu-176 (R 0.4 mm)", "delivery = EOB + 24 h cooling + 36 h shipping = 60 h after EOB"),
            "Te": ("20 g natural TeO2 (R 6 mm, relative density 0.7)", "delivery 60 h after EOB, I-131 decayed from EOB to delivery"),
            "Cu": ("500 mg natural Cu rod (R 1.5 mm)", "delivery 6 h after EOB, Cu-64 decayed from EOB to delivery")}
    with contextlib.redirect_stdout(io.StringIO()):
        res_, tg, occ = l_capacity.main()
    for k, t in tg.items():
        tc = f"; inputs (tag c): the Ch 25 teaching target as the book chose it ({CAPS[k][0]}), the 2.2 cm spacing; cross sections are evaluated data (tag a)"
        real = (f"; for the real cylinder, {10 * t['length']:.1f} mm long, by the reversed Monte Carlo of l_finite.py (standard error below 0.0007); "
                f"infinitely long cylinder: G {t['g']:.4f}, F_inc {t['finc']:.4f}, S {t['s']:.4f}, array4 {t['af']:.4f}")
        tc = real + tc
        put(f"target.{k}.G_th", t["g_real"], "-", "Ch 25 teaching target, self-shielding G (Lu: thermal and resonance part together; Te, Cu: Maxwellian 1/v)" + tc, tag="m")
        put(f"target.{k}.F_inc", t["f_real"], "-", "incident flux at the body / undisturbed flux (= S / G); until 2026-12-23 a diffusion (Robin) value that was above 1 for thin bodies" + tc, tag="m")
        put(f"target.{k}.S", t["s_real"], "-", "S = G F_inc, multiplies the Ch 25 capture RATE; the activity of a target that is used up (Lu) is NOT proportional to it" + tc, tag="m")
        put(f"target.{k}.array4", t["af_real"], "-", "mean mutual factor of a 2 x 2 layout, 2.2 cm spacing, infinite water; do not multiply by the whole-trap loss 1/(1 + dSigma/Sigma_eff): both count the same missing neutrons" + tc, tag="m")
    for p in l_positions.positions():
        for q, u in (("phi_th", "n/(cm2 s)"), ("phi2", "n/(cm2 s)"), ("f", "-")):
            if p[q] is not None:
                tag, why = p["prov"][q]        # authored per value in l_positions.PROV, never inferred
                note = f"{why}; phi_th = n_th v0, phi2 = n vbar kind (D-904)"
                if p["name"].startswith("graphite") and q in ("phi_th", "phi2"):
                    note += ("; phi_th and phi2 here come from independent sources, so "
                             "their ratio is NOT a spectrum conversion factor")
                put(f"position.{slug(p['name'])}.{q}", p[q], u, note, tag=tag, source=why)
    sd = data.reg("ch25.schedule")
    for k, r in res_.items():
        iso = r["cs"]["iso"]
        what, clock = CAPS[k]
        extra = {"Lu": "; Lu chain rests on open U-050 (Lu-176 sigma0 and I0 differ 3.8 % and 18 % between Atlas and ENDF/B-VII.1): +-3.8 % in the Lu-176 Sigma_a moves G by -2.6 % / +2.8 % (l_shield.txt)",
                 "Te": "; rests on sigma(I-131) 80 b recalled (U-244) inherited from the Chapter 25 key; Te-131m ingrowth after EOB not counted",
                 "Cu": ""}[k]
        up = 100 * (tg[k]["s_real"] * tg[k]["af_real"] / (tg[k]["s"] * tg[k]["af"]) - 1)
        extra += (f"; S and the 4-array factor are those of the real cylinder ({10 * tg[k]['length']:.1f} mm long, l_finite.txt), "
                  f"their product is {up:.1f} % above that of infinitely long cylinders")
        how = ("; activity by Chapter 25's two-step solution at the reduced rate (target consumption included, S held at its start value)"
               if k == "Lu" else "; activity proportional to the rate")
        sig_c = "tag c on the Chapter 25 teaching inputs"
        if k == "Lu":
            sa_how = (f"Sigma_a = {tg[k]['sa']:.4f} /cm of the {l_capacity.basis('Lu', 'theta_Lu176'):.0%}-enriched pellet, "
                      f"summed over Lu-176, Lu-175 and O (Lu-175 and O add {tg[k]['sa'] / tg[k]['sa_176'] - 1:+.2%} to the "
                      f"retired Lu-176-only {tg[k]['sa_176']:.4f}; S of an infinite cylinder {tg[k]['s']:.4f}, on that retired basis {tg[k]['s_176']:.4f})")
        elif k == "Te":
            sa_how = f"Sigma_a = {tg[k]['sa']:.4f} /cm summed over natural Te and two O"
        else:
            sa_how = f"Sigma_a = {tg[k]['sa']:.4f} /cm of natural Cu (both isotopes)"
        basis = (f"one capsule = {what}; {clock}; Ch 25 key {r['cs']['key']} = {r['a25_raw']:.6g} GBq for "
                 f"{r['mass']:.6g} mg at {r['cs']['tirr']:g} d, scaled to the capsule mass; capture rate x S = {tg[k]['s_real']:.4f} "
                 f"({sa_how}) x 4-array factor {tg[k]['af_real']:.4f}{how}{extra}; inputs (tag c): capsule mass, geometry and "
                 f"enrichment as the book chose them, the delivery clock, the 1 d turnaround, the Chapter 25 teaching key (itself built from the ANL BOL trap flux, tag b); cross sections are evaluated data (tag a)")
        put(f"capacity.{iso}.per_capsule_GBq", r["per"], "GBq", "activity of ONE capsule at delivery; " + basis,
            tag="m", source="Chapter 26 model on the Chapter 25 hand-over (" + sig_c + ")")
        put(f"capacity.{iso}.per_cycle_GBq", r["cap"], "GBq",
            f"all capsules of one cycle with the whole trap given to this isotope: 4 lateral x 3 axial sites, axial weights "
            f"{r['slots'][0]:.3f}/{r['slots'][1]:.3f}/{r['slots'][2]:.3f}, {r['nb']} batches per cycle = "
            f"floor({l_capacity.C14_FPD:g} / ({r['cs']['tirr']:g} d + 1 d turnaround)); " + basis,
            tag="m", source="Chapter 26 model on the Chapter 25 hand-over (" + sig_c + ")")
    for nm, v, how in zip(("this_model", "anl_peak"), l_capacity.place_factors(),
                          ("this chapter's 2-D trap model (centre over mean 1.461)",
                           "the same flux shape made flatter until its centre has the ANL value 1.359")):
        put(f"capacity.place_2x2.{nm}", v, "-",
            f"thermal flux at each of the four places of the 2 x 2 layout over the mean of the empty trap: {how}. "
            "NOT contained in capacity.*.per_capsule_GBq, per_cycle_GBq or demand.*.share_of_trap, which stand on the trap mean flux; "
            "it applies to the thermal part only; inputs (tag c): the 2.2 cm spacing and the fixed edge flux of the model", tag="m")
    cc = t26("capacity")
    ann = {"Lu_Ch_5_basis": f"{l_capacity.LU_DOSES_A:g} doses per year (Chapter 5 therapy count, tag c) x {l_capacity.LU_DOSE_GBQ:g} GBq per dose (A-087, tag c)",
           "I-131_Ch_5_basis": f"{cc['i131_doses_per_week']} doses per week x {cc['i131_dose_GBq']} GBq per dose (planning values, tag c) x 365.25/7 weeks per year",
           "Cu-64_Ch_5_basis": f"{cc['cu64_doses_per_week']} doses per week x {cc['cu64_dose_GBq']} GBq per dose (planning values, tag c) x 365.25/7 weeks per year",
           "Lu_Ch_25_week": f"Chapter 25 scheduling weekly figure {sd['demand_lu_GBq']:g} GBq per {sd['week_d']:g} d x 365.25/{sd['week_d']:g}",
           "I-131_Ch_25_week": f"Chapter 25 scheduling weekly figure {sd['demand_i131_GBq']:g} GBq per {sd['week_d']:g} d x 365.25/{sd['week_d']:g}",
           "Cu-64_Ch_25_week": f"Chapter 25 scheduling weekly figure {sd['demand_cu_GBq']:g} GBq per {sd['week_d']:g} d x 365.25/{sd['week_d']:g}"}
    for nm, (d, cap, frac, nb) in occ.items():
        sl = slug(nm)
        wk = "Ch_25_week" in sl
        ill = ("WARNING: built on the Ch 25 scheduling-exercise input (register A-487, tag c, illustrative), NOT a demand estimate; "
               if wk else "modelled clinical demand; ")
        base = (f"{ill}annual delivered activity = {ann[sl]}, divided by processing yield 0.80 (tag c) and by "
                f"{l_capacity.CYCLES_A:g} cycles per year (Chapter 14: the {l_capacity.C14_FPD:g} d cycle is computed from ANL data, tag b, "
                f"plus the {l_capacity.OUTAGE_D:g} d teaching outage, tag c)")
        if sl.startswith("Lu") and sl.endswith("Ch_5_basis"):
            src = "Chapter 5 therapy count and dose (A-087, tag c) with Chapter 14 cycle data; Chapter 26 model"
        elif sl.endswith("Ch_5_basis"):
            src = ("Chapter 26 planning doses per week (tag c; Chapter 5 fixes no I-131 or Cu-64 dose) "
                   "with Chapter 14 cycle data; Chapter 26 model")
        else:
            src = "Chapter 26 model; inputs Chapter 5 / 14 / 25 (tag c)"
        put(f"demand.{sl}.GBq_per_cycle", d, "GBq", base, tag="m", source=src)
        put(f"demand.{sl}.share_of_trap", frac, "-", "demand / per_cycle capacity of the whole trap given entirely to one isotope (the same one); " + base,
            tag="m", source=src)
    check_tags(out)
    return out


# The tag of every key is authored at its put() call (or in l_positions.PROV); these two
# lists are the independent statement of the invariant and the build breaks if a key is
# retagged against it (D-929a, D-936).
B_KEYS = {"position.flux_trap_centre.phi2", "position.flux_trap_average.phi2", "position.in-core_fuel_avg.phi2"}
C_KEYS = {"position.in-core_fuel_avg.f",
          "position.graphite_row.phi_th", "position.graphite_row.f",
          "position.pneumatic_tube.phi_th", "position.pneumatic_tube.f"}


def check_tags(out: dict) -> None:
    """c = a value the book chooses; b = a published benchmark; m = a result the program computes."""
    for k, v in out.items():
        want = "b" if k in B_KEYS else "c" if k in C_KEYS else "m"
        assert v["tag"] == want, (k, v["tag"], want)
        if v["tag"] == "m":
            assert "tag c" in v["note"], f"{k}: a computed value must name its tag c input in the note"
    assert B_KEYS | C_KEYS <= set(out), (B_KEYS | C_KEYS) - set(out)


BODIES = [("Au_foil_25_um", "ورقه طلا، $25\\ \\mathrm{\\mu m}$"), ("Au_foil_100_um", "ورقه طلا، $100\\ \\mathrm{\\mu m}$"),
          ("Au_wire_R_0_25_mm", "سیم طلا، شعاع $0.25\\ \\mathrm{mm}$"), ("Co_wire_R_0_5_mm", "سیم کبالت، شعاع $0.5\\ \\mathrm{mm}$"),
          ("Cu_rod_R_1_5_mm", "میله مس، شعاع $1.5\\ \\mathrm{mm}$"), ("Lu2O3_pellet_natural_Lu", "اکسید لوتسیم طبیعی، شعاع $0.4\\ \\mathrm{mm}$"),
          ("Lu2O3_pellet_80_Lu-176", "اکسید لوتسیم ۸۰ درصد، شعاع $0.4\\ \\mathrm{mm}$")]
PLACES = [("flux_trap_centre", "تله شار، مرکز"), ("flux_trap_average", "تله شار، میانگین"), ("in-core_fuel_avg", "قلب، میانگین سوخت"),
          ("graphite_row", "ردیف گرافیت"), ("reflector_pitch_4", "بازتابنده، گام ۴"), ("reflector_pitch_5", "بازتابنده، گام ۵"),
          ("pneumatic_tube", "لوله پنوماتیکی")]
FA_TAG = {"a": "(الف)", "b": "(ب)", "c": "(ج)", "m": "(م)"}


def sci(v: float, d: int = 3) -> str:
    if v == 0 or 1e-2 <= abs(v) < 1e5:
        if abs(v) < 1:
            return f"${v:.{d}f}$"
        n = d - math.floor(math.log10(abs(v)))          # d + 1 significant digits
        return f"${round(v, n):.{max(n, 0)}f}$"
    m, e = f"{v:.{d}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def table(out: dict) -> None:
    """Generated fragment chapters/26/_26-gen-handover.qmd (D-013): four grouped tables."""
    def c(key: str, d: int = 3, tag: bool = False) -> str:
        if key not in out:
            return "–"
        return sci(out[key]["value"], d) + (" " + FA_TAG[out[key]["tag"]] if tag else "")
    ln = ["<!-- GENERATED by companion/ch26/handover.py; do not edit. -->", "",
          "| جسم | $G_\\mathrm{th}$ | $G_\\mathrm{epi}$ | $G_\\mathrm{tot}$، تله شار | $G_\\mathrm{tot}$، قلب |", "|:--------------|--:|--:|--:|--:|"]
    ln += [f"| {fa} | {c(f'shield.{k}.G_th')} | {c(f'shield.{k}.G_epi_trap')} | {c(f'shield.{k}.G_total_trap')} | {c(f'shield.{k}.G_total_in-core')} |" for k, fa in BODIES]
    ln += ["", ": خودحفاظی هفت جسم، همه با برچسب (م). غنای لوتسیم بر حسب [Lu-176]{.ltr} است. برای طلا، کبالت و مس، $G_\\mathrm{th}$ این‌جا میانگین روی طیف ماکسولی است؛ در @tbl-ch26-e-forms همه نوترون‌های زیر $0.5$ الکترون‌ولت شمرده شده‌اند و مقدارها تا $0.002$ بزرگ‌ترند. خط تیره: داده تشدید در کتاب نیست. {#tbl-ch26-u-shield}", "",
           "| هدف، با طول واقعی | $G$ | $F_\\mathrm{inc}$ | $S$ | $a_4$ |", "|:--------------|--:|--:|--:|--:|"]
    ln += [f"| {fa} | {c(f'target.{k}.G_th')} | {c(f'target.{k}.F_inc')} | {c(f'target.{k}.S')} | {c(f'target.{k}.array4')} |"
           for k, fa in (("Lu", "لوتسیم ۶۰ درصد، ۱۰ میلی‌گرم"), ("Te", "اکسید تلوریم، ۲۰ گرم"), ("Cu", "مس، ۵۰۰ میلی‌گرم"))]
    ln += ["", ": ضریب‌های سه هدف فصل @sec-ch25، همه با برچسب (م). شعاع‌ها: لوتسیم $0.4$، تلوریم $6$ و مس $1.5$ میلی‌متر. غنای لوتسیم بر حسب [Lu-176]{.ltr} است. {#tbl-ch26-u-targets}", "",
           "| جایگاه | $\\phi_\\mathrm{th}$ | $\\phi_2$ | $f$ |", "|:---------|:-----------|:-----------|:------|"]
    ln += [f"| {fa} | {c(f'position.{k}.phi_th', 3, True)} | {c(f'position.{k}.phi2', 3, True)} | {c(f'position.{k}.f', 1, True)} |" for k, fa in PLACES]
    ln += ["", ": جایگاه‌ها، بدون هدف. شارها در $\\mathrm{cm^{-2}\\,s^{-1}}$. {#tbl-ch26-u-positions}", "",
           "| ایزوتوپ | یک کپسول | یک چرخه | تقاضای آموزشی | سهم از ظرفیت (درصد) | تمرین هفتگی | سهم از ظرفیت (درصد) |", "|:------|--:|--:|--:|--:|--:|--:|"]
    pc = lambda k: f"${100 * out[k]['value']:.2g}$"
    ln += [f"| {fa} | {c(f'capacity.{i}.per_capsule_GBq')} | {c(f'capacity.{i}.per_cycle_GBq', 2)} | {c(f'demand.{d}_Ch_5_basis.GBq_per_cycle', 2)} | "
           f"{pc(f'demand.{d}_Ch_5_basis.share_of_trap')} | {c(f'demand.{d}_Ch_25_week.GBq_per_cycle', 2)} | {pc(f'demand.{d}_Ch_25_week.share_of_trap')} |"
           for i, d, fa in (("Lu-177", "Lu", "لوتسیم ۱۷۷"), ("I-131", "I-131", "ید ۱۳۱"), ("Cu-64", "Cu-64", "مس ۶۴"))]
    ln += ["", ": ظرفیت هنگام تحویل و تقاضا، در گیگابکرل، همه با برچسب (م). تقاضا و سهم از ورودی‌های (ج) ساخته شده‌اند. پایه: همه تله شار برای همان ایزوتوپ و شار میانگین تله شار؛ ضریب جای هدف در آن نیست. {#tbl-ch26-u-capacity}", ""]
    with open(os.path.join(os.path.dirname(COMP), "chapters", "26", "_26-gen-handover.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(ln))


def main() -> None:
    out = build()
    table(out)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    rep = Report()
    bs = [k for k, v in out.items() if v["tag"] == "b"]
    cs = [k for k, v in out.items() if v["tag"] == "c"]
    n_m = sum(v["tag"] == "m" for v in out.values())
    rep.line(f"{len(out)} keys; each has six fields in handover.json (value, unit, note,")
    rep.line("tag, source, retrieved). Tags: c = a value the book chooses, b = a")
    rep.line("benchmark, m = a result this program computes (the note names its c input).")
    rep.line(f"{n_m} keys are tag m; these {len(bs)} are tag b:")
    for k in bs:
        rep.line("  " + k)
    rep.line(f"and these {len(cs)} are tag c:")
    for k in cs:
        rep.line("  " + k)
    rep.line()
    for k, v in out.items():
        assert len(k) <= 56, k
        rep.kv(k, v["value"], ".5g", v["unit"], width=min(58, 76 - len(format(v["value"], ".5g")) - len(v["unit"]) - 1))
    save(rep, "handover")


if __name__ == "__main__":
    main()
