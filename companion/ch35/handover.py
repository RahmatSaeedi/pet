"""Chapter 35 hand-over (D-929/D-936 schema): every key carries
{value, unit, note, tag, source, retrieved}. Tags are AUTHORED per value:
  a  read from NIST table values (mu_en/rho of air at 0.5 and 0.6 MeV)
  b  PRINTED in ICRP Publication 103 (limits, carer constraint)
  m  computed by this book; the note names each input's own tag
There is no (c) key: assumptions of this chapter live in the register
(group ch35, A-680...). Key NAMES identify an object or a basis, never a
magnitude. Notes that state a basis are built from the computing variables.
Chapters 60 and 70 and the design studio read these keys by name.
Writes expected/handover.json, handover.txt, chapters/35/_35-gen-handover.qmd."""
from __future__ import annotations

import json
import os

import common as c
from common import data, m, Report, ROOT, RETRIEVED
import l_e_bladder as lb
import l_e_intake as li
import l_f_alara as la
import workflow as wf
from near_body import factor as w32
import we3_finger as w3
import we5_family as w5
import alara_opts as ao
from l_g_programme import exceed_table

JSON = os.path.join(ROOT, "companion", "ch35", "expected", "handover.json")
NL = chr(10)


def num(x):
    t = format(x, ".4g")
    if x >= 1e4 or "e" in t:
        a, b = format(x, ".2e").split("e")
        return "$" + a + r"\times10^{" + str(int(b)) + "}$"
    return "$" + t + "$"


# [start: build]
def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag, source="Chapter 35 model"):
        assert note and source and RETRIEVED and tag in ("a", "b", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    g = c.gamma_f18()
    p = c.f18()
    t = data.nuclear()["photon_energy_absorption"]
    nist = "NIST XrayMassCoef (Hubbell and Seltzer), table page read"
    put("nist.mu_en_rho_air.0p5MeV", t["mu_en_rho_cm2_g"]["air"][0], "cm2/g",
        "mass energy-absorption coefficient of dry air at 0.5 MeV, as printed", "a", nist)
    put("nist.mu_en_rho_air.0p6MeV", t["mu_en_rho_cm2_g"]["air"][1], "cm2/g",
        "mass energy-absorption coefficient of dry air at 0.6 MeV, as printed", "a", nist)
    lim = data.reg("icrp103.limits_planned")
    icrp = "ICRP Publication 103 (2007) Table 6, full text hosted by US NRC ML12338A682"
    put("icrp103.limit.occupational_effective_avg5", lim["occupational_effective_mSv_per_a_avg5"],
        "mSv/a", "ICRP recommendation, averaged over 5 years, 50 mSv in any single year; the legal "
        "limit is a jurisdiction input and is not derived here", "b", icrp)
    put("icrp103.limit.public_effective", lim["public_effective_mSv_per_a"], "mSv/a",
        "ICRP recommendation for the public in planned situations", "b", icrp)
    put("icrp103.constraint.carer_per_episode", data.reg("icrp103.carer_constraint"), "mSv/episode",
        "ICRP 103 para 351 (quoting ICRP 94): reasonable for carers and comforters of released patients",
        "b", "ICRP Publication 103 (2007) para 351")
    t_rows = wf.per_task()
    tot = sum(x[3] for x in t_rows)
    w = data.reg("ch35.workflow")
    base = (f"one technologist, {w['patients_per_technologist_per_day']:.0f} patients/day, "
            f"{w['work_days']:.0f} days, 250 MBq per patient (A-008 (c)), distances and times (c), "
            f"patient factor of Chapter 32's body model at the distance of each task "
            f"(0.5 m: {w32(0.5):.3f}; 1 m: {w32(1.0):.3f})")
    front = f"; effective dose = air kerma x {c.effective_per_kerma():.2f} (ICRP 116, from the front (b))"
    put("dose.workflow.technologist_per_patient.unshielded", tot, "uGy", "air kerma: " + base, "m")
    put("dose.workflow.technologist_annual.unshielded", wf.annual_msv(tot), "mSv/a", base + front, "m")
    import we2_workflow as w2
    sc = w2.scenarios()
    put("dose.workflow.technologist_annual.three_measures", wf.annual_msv(sc[3][1]), "mSv/a",
        base + front + f"; with syringe shield {w['syringe_shield_transmission']}, patients at twice the "
        "distance and no assay task (all (c))", "m")
    par = data.reg("ch35.finger_handling")
    _, _, _, pg = w3.finger_per_gbq(g, par)
    put("finger.photon_dose_per_GBq.unshielded_syringe", pg / 1000.0, "mGy/GBq",
        f"air kerma at the finger (not an equivalent dose), line source {par['liquid_column_cm']} cm at {par['finger_distance_cm']} cm, "
        f"{par['seconds_per_syringe']} s per {par['activity_per_syringe_MBq']} MBq syringe (all (c)); "
        "photon term only, positron skin dose NOT included (U-346)", "m")
    fam = data.reg("ch35.family")
    a = data.reg("fdg.admin_activity_MBq")
    teach, ref = w5.episode(g, a, fam["release_after_min"], fam["distance_m"], 1.0, 1.0, p["t_half_h"])
    put("family.episode.reference_case", ref, "uSv/episode",
        f"{a:.0f} MBq injected, released {fam['release_after_min']:.0f} min later, {fam['distance_m']} m "
        "for the whole decay, no body, no room scatter; effective dose for a field from the front (ICRP 116, b)", "m")
    lo, hi = li.toy_coefficient(75.0, 0.0), li.toy_coefficient(75.0, 1.0)
    put("intake.F18.toy_coefficient.low", lo, "Sv/Bq",
        "uniform whole body, 75 kg (c), physical decay only, positron energy only; NOT an ICRP OIR "
        "coefficient (U-340); for inhalation the published value is 2 to 4 times the high key", "m")
    put("intake.F18.toy_coefficient.high", hi, "Sv/Bq",
        "as the low key but all annihilation-photon energy absorbed", "m")
    rows, alpha, crf = ao.options()
    by = {o["name"]: o for o in rows}
    dC = by["B"]["annual"] - by["A"]["annual"]
    dS = by["A"]["S_pmSv"] - by["B"]["S_pmSv"]
    put("alara.break_even_alpha.wall_A_to_wall_B", m.break_even_alpha(dC, dS) * 1000.0,
        "currency/person-Sv",
        f"capital costs {by['A']['capital']:.0f} and {by['B']['capital']:.0f} (c), transmissions "
        f"{by['A']['B']:.2f} and {by['B']['B']:.2f} (c, standing for the Chapter 34 barrier method, U-343), "
        f"unshielded dose per person and group size from the register (c), CRF {crf:.5f} from rate and life (c)", "m")
    par_b = data.reg("ch35.bladder")
    put("bladder.cumulated_activity.first_void_2h", lb.a_tilde_s(2.0, par_b), "Bq s per Bq",
        f"urinary fraction {par_b['urinary_fraction']} and rate {par_b['rate_per_min']}/min (c), first void "
        f"2 h then every {par_b['later_void_interval_h']} h (c); toy, not ICRP 128 biokinetics", "m")
    mon = data.reg("ch35.monitoring")
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    ex = exceed_table(mon, cons)
    put("monitor.exceed_constraint.probability_one_person", ex[1][1], "-",
        f"lognormal annual dose, median {mon['median_mSv_per_a']} mSv, GSD {mon['gsd']} (c); "
        f"constraint {cons} mSv/a (c)", "m")
    s_net, lc, ld = __import__("l_g_monitor").levels(mon["badge_reading_sigma_mSv"])
    put("monitor.detection_limit.one_badge_net", ld, "mSv",
        f"reading sigma {mon['badge_reading_sigma_mSv']} mSv (c), control subtracted, z = 1.645 both errors", "m")
    return out
# [end: build]


def load_handover() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    h = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("Chapter 35 hand-over: tags a b m; source and date in the JSON")
    for k, v in h.items():
        r.line(f"{k[:50]}")
        r.line(f"   {v['value']:.5g} {v['unit']} ({v['tag']})")
    r.save("companion/ch35/expected/handover.txt")
    tag = {"a": "(الف)", "b": "(ب)", "c": "(ج)", "m": "(م)"}
    fa = {"nist": ("ضریب جذب انرژی جرمی هوا، در $500$ و $600\\ \\mathrm{keV}$؛ مقدار $511$ از درون‌یابی میان این دو می‌آید", "$\\mathrm{cm^2/g}$"),
          "icrp103.limit": ("حد دز توصیه‌شده [ICRP]{.ltr}: کارکنان، مردم", "$\\mathrm{mSv/a}$"),
          "icrp103.constraint": ("قید پیشنهادی [ICRP]{.ltr} برای همراه بیمار، هر دوره درمان یا آزمایش (نه عدد پردیس)", "$\\mathrm{mSv}$"),
          "dose.workflow.technologist_per": ("کرمای هوا در جای کارشناس، هر بیمار، بی‌حفاظ", "$\\mathrm{\\mu Gy}$"),
          "dose.workflow.technologist_annual": ("دز مؤثر سالانه کارشناس، تابش از جلو: بی‌حفاظ؛ با سه تغییر", "$\\mathrm{mSv/a}$"),
          "finger": ("کرمای فوتون در جای انگشت، هر گیگابکرل، سرنگ بی‌حفاظ", "$\\mathrm{mGy/GBq}$"),
          "family": ("دز مؤثر در یک متری $250\\ \\mathrm{MBq}$ برهنه (بدون بدن بیمار)، از دقیقه $100$ تا واپاشی کامل", "$\\mathrm{\\mu Sv}$"),
          "intake": ("دو کران ضریب دز ورود فلوئور ۱۸ (پخش یکنواخت، بدون دفع؛ برای تنفس کم نشان می‌دهد)", "$\\mathrm{Sv/Bq}$"),
          "alara": ("آلفای سربه‌سر دو دیوار [A]{.ltr} و [B]{.ltr}", "واحد پول بر نفر-سیورت"),
          "bladder": ("فعالیت انباشته مثانه، هر بکرل تزریقی، نخستین تخلیه در ساعت $2$", "$\\mathrm{Bq\\,s/Bq}$"),
          "monitor.exceed": ("احتمال این‌که دز سالانه یک نفر از قید آموزشی بیشتر شود (گروه آموزشی درس)", "بی‌یکا"),
          "monitor.detection": ("حد آشکارسازی یک دزیمتر، خواندن خالص، $H_\\mathrm p(10)$", "$\\mathrm{mSv}$")}
    rows = ["| چه عددی | مقدار | یکا | نام کلیدها | منشأ |", "|:-----|:---|:--|:------|:-:|"]
    seen = 0
    for pre, (nm, u) in fa.items():
        ks = [k for k in h if k.startswith(pre)]
        seen += len(ks)
        vals = "، ".join(num(h[k]["value"]) for k in ks)
        rows.append(f"| {nm} | {vals} | {u} | [`{pre}.*`]{{.ltr}} | {tag[h[ks[0]]['tag']]} |".replace("technologist_per.*", "*").replace("technologist_annual.*", "*"))
    assert seen == len(h), (seen, len(h))
    cap = "جدول تحویل فصل: عددهایی که فصل‌های دیگر و کارگاه می‌خوانند {#tbl-ch35-handover}"
    txt = ("<!-- GENERATED by companion/ch35/handover.py; do not edit. -->" + NL + NL + NL.join(rows)
           + NL + NL + ": " + cap + NL)
    with open(os.path.join(ROOT, "chapters", "35", "_35-gen-handover.qmd"), "w",
              encoding="utf-8", newline=NL) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
