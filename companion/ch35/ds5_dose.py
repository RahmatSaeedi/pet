"""Design studio DS-V, tasks 4, 5 and 6: one technologist on both sides of the
office wall for a year; what the next sheet and the syringe shield are worth;
what a dosimeter can see of either.
Output: expected/ds5_dose.txt"""
from __future__ import annotations

import math

import common as c35
import ds5_barrier as BAR
import ds5_source as S
import workflow as wf
from ds5_lib import R, Report, load, read_kv

m = c35.m
zeros = load(35, "l_g_zeros")
PER_DAY, DAYS = (R("ch35.workflow")[k] for k in ("patients_per_technologist_per_day", "work_days"))
CAMPUS_DAY = R("pet.scanners") * R("ch34.uptake_room")["patients_per_scanner_day"]
CAMPUS = CAMPUS_DAY * DAYS                       # patients a year
FLOW = CAMPUS_DAY / R("pet.technologists")       # patients a day for one of four
COME = BAR.thickness()["fac"]["come"]            # share of the planned patients that come
HSTAR = read_kv(34, "l_gate", "H*(10) over air kerma, 511 keV (Sv/Gy)")


# [start: bedside]
def bedside() -> dict:
    """Air kerma per patient (uGy) and effective dose a year (mSv), adding one
    measure after another. The body factor belongs to a distance (near_body)."""
    t = R("ch35.workflow")["syringe_shield_transmission"]
    cases = {"bare": {}, "shield": dict(shield_T=t), "distance": dict(shield_T=t, dist_scale=2.0),
             "all": dict(shield_T=t, dist_scale=2.0, drop=("assay",))}
    k = {name: wf.per_task(**kw) for name, kw in cases.items()}
    per = {name: sum(x[3] for x in v) for name, v in k.items()}
    year = {name: wf.annual_msv(v) for name, v in per.items()}
    syringe = sum(x[3] for x in k["bare"][:2])
    sy_all = k["all"][1][3]
    pa_all = per["all"] - sy_all
    con = R("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    sh = R("ch35.constraint_budget")["shares"]
    k3 = (con / year["all"] * per["all"] - sy_all) / pa_all            # patient this much stronger
    return dict(tasks=k, per=per, year=year, syringe=syringe, patient=per["bare"] - syringe,
                assay_first=wf.annual_msv(k["bare"][0][3]),         # the last measure, taken alone
                con=con, share2=(sh["hot_lab"] + sh["pet_uptake_scanner"]) * con,
                s152=wf.measured_over_model(), k3=k3,
                strong=wf.annual_msv(sy_all + wf.measured_over_model() * pa_all),
                longer=con / year["all"],             # all times longer, or more patients
                flow={n: v * FLOW / PER_DAY for n, v in year.items()},       # 4.5 a day
                expected={n: v * FLOW / PER_DAY * COME for n, v in year.items()},
                collective=per["bare"] * c35.effective_per_kerma("AP") * CAMPUS / 1000.0)
# [end: bedside]


# [start: behind]
def behind() -> dict:
    """The same person in the office: half the day, 3.2 m from the patient on
    average, body factor of 2.5 m. BASIS of the studio, on both sides of the
    wall: every planned patient comes. `expected` puts the share that comes
    back in (its partner is bedside()["expected"])."""
    s = S.source()
    w, t = S.wall(s), BAR.thickness()
    f = t["fac"]
    bare = w["bare"] * f["half"] * f["dist"] * f["body"]
    trans = {"none": 1.0, "narrow": w["Pb"]["over"] * w["B"], "sheets": t["over"](t["n"]) * w["B"],
             "one more": t["over"](t["n"]) * w["B"] * t["sheet_factor"]}
    return dict(bare=bare, trans=trans, year={k: bare * v for k, v in trans.items()},
                clerk={k: w["bare"] * v for k, v in trans.items()},
                expected={k: bare * v * f["come"] for k, v in trans.items()},
                at_wall=w["bare"] * f["body"] * trans["sheets"],
                at_wall_narrow=w["bare"] * f["body"] * trans["narrow"])
# [end: behind]


# [start: worth]
def worth() -> dict:
    """Money value of the dose one step saves in a year (alpha), and the
    capital that value would repay (capital recovery factor)."""
    av = R("ch35.alara_value")
    al, crf = av["alpha_per_person_Sv"], m.crf(av["discount_rate"], av["life_years"])
    b, h = bedside(), behind()
    y = b["year"]
    steps = {"sheet": h["clerk"]["sheets"] * (1 - BAR.thickness()["sheet_factor"]),
             "wall": h["clerk"]["none"] - h["clerk"]["sheets"],
             "shield": y["bare"] - y["shield"], "distance": y["shield"] - y["distance"],
             "assay last": y["distance"] - y["all"], "assay first": b["assay_first"]}
    return dict(alpha=al, crf=crf, saved=steps,
                year={k: v / 1000 * al for k, v in steps.items()},
                capital={k: v / 1000 * al / crf for k, v in steps.items()})
# [end: worth]


# [start: badge]
def badge() -> dict:
    """What a dosimeter reads. On a person: Hp(10) = 1.22 E, photons from the
    front. On a wall, with no body behind it: H*(10) = 1.23 Sv per Gy of kerma."""
    s_net, lc = zeros.setup()
    q = c35.hp10_per_kerma() / c35.effective_per_kerma("AP")
    b, h = bedside(), behind()
    e = {"bedside, bare": b["year"]["bare"], "bedside, all": b["year"]["all"],
         "office, no wall": h["year"]["none"], "office, narrow": h["year"]["narrow"],
         "office, sheets": h["year"]["sheets"], "no dose": 0.0}
    out = {}
    for k, v in e.items():
        d = q * v / 12
        p = m.norm_cdf((lc - d) / s_net)
        out[k] = dict(month=d, year=q * v, z=(lc - d) / s_net, seen=1 - p, twelve=p ** 12)
    wall = {k: dict(d=HSTAR * v, z=(lc - HSTAR * v) / s_net, seen=1 - m.norm_cdf((lc - HSTAR * v) / s_net))
            for k, v in (("sheets", h["at_wall"]), ("narrow", h["at_wall_narrow"]))}
    return dict(s=s_net, lc=lc, ld=2 * lc, q=q, groups=out, wall=wall,
                apart=(wall["narrow"]["d"] - wall["sheets"]["d"]) / s_net, sum_noise=s_net * math.sqrt(12))
# [end: badge]


def main():
    b, h, w, g = bedside(), behind(), worth(), badge()
    r = Report()
    r.line("DS-V task 4: a year at the bedside (technologist, 1750 patients)")
    r.table(["task", "s", "f x rate uGy/h", "uGy"],
            [[x[0], t["seconds"], x[2], x[3]] for x, t in zip(b["tasks"]["bare"], R("ch35.workflow")["tasks"])],
            ["", ".0f", ".1f", ".3f"])
    r.kv("syringe / patient (uGy)", b["syringe"], ".3f")
    r.kv("  patient", b["patient"], ".3f")
    for k in b["per"]:
        r.kv(f"{k}: per patient (uGy)", b["per"][k], ".3f")
        r.kv("  effective dose a year (mSv)", b["year"][k], ".3f")
    r.kv("patients a year, campus", CAMPUS, ".0f")
    for k in ("bare", "all"):
        r.kv(f"{k}: year with 4.5 patients a day (mSv)", b["flow"][k], ".3f")
        r.kv("  and 81 % of them come", b["expected"][k], ".3f")
    r.kv("all technologists together, bare (person-mSv)", b["collective"], ".1f")
    r.kv("measured over model, 152 patients, no urine loss", b["s152"], ".3f")
    r.kv("three measures with that rate at the patient (mSv)", b["strong"], ".3f")
    r.kv("patient this much stronger gives 3 mSv", b["k3"], ".3f")
    r.kv("all times this much longer give 3 mSv", b["longer"], ".3f")
    r.line()
    r.line("the same person behind the wall (mSv a year)")
    r.kv("product of the three use factors", h["bare"] / h["clerk"]["none"], ".4f")
    for k in h["year"]:
        r.kv(f"{k}: transmission", h["trans"][k], ".4f")
        r.kv("  technologist, half the day", h["year"][k], ".4f")
        r.kv("  clerk, full time at 2.5 m, as designed", h["clerk"][k], ".4f")
    r.kv("bedside over office, bare", b["year"]["bare"] / h["year"]["sheets"], ".0f")
    r.kv("bedside over office, three measures", b["year"]["all"] / h["year"]["sheets"], ".0f")
    r.kv("bedside, three measures, over office without a wall", b["year"]["all"] / h["year"]["none"], ".1f")
    for name, x, y in (("full programme", b["year"], h["year"]), ("expected year", b["expected"], h["expected"])):
        r.kv(f"{name}: three measures + office without a wall", x["all"] + y["none"], ".3f")
        r.kv(f"{name}: three measures + 14 sheets", x["all"] + y["sheets"], ".3f")
        r.kv(f"{name}: bare + 14 sheets", x["bare"] + y["sheets"], ".3f")
    r.line()
    r.line("DS-V task 5: what one step is worth, alpha 1e5 per person-Sv")
    r.kv("capital recovery factor", w["crf"], ".4f")
    for k in w["saved"]:
        r.kv(f"{k}: saved (mSv a year, one person)", w["saved"][k], ".4f")
        r.kv("  worth a year", w["year"][k], ".2f")
        r.kv("  capital it repays", w["capital"][k], ".0f")
    r.kv("shield over sheet", w["saved"]["shield"] / w["saved"]["sheet"], ".0f")
    r.line()
    r.line("DS-V task 6: what the dosimeter sees")
    r.kv("sigma_net (mSv)", g["s"], ".4f")
    r.kv("L_C (mSv)", g["lc"], ".4f")
    r.kv("Hp(10) over effective dose, front", g["q"], ".3f")
    r.table(["who", "month mSv", "year mSv", "z", "P(seen)", "P(12 zeros)"],
            [[k, v["month"], v["year"], v["z"], v["seen"], v["twelve"]] for k, v in g["groups"].items()],
            ["", ".4f", ".4f", ".2f", ".4f", ".4f"])
    r.kv("noise of a sum of twelve (mSv)", g["sum_noise"], ".3f")
    for k, v in g["wall"].items():
        r.kv(f"dosimeter on the wall one year, {k} (mSv)", v["d"], ".4f")
        r.kv("  z", v["z"], ".2f")
        r.kv("  P(seen)", v["seen"], ".3f")
    r.kv("the two walls apart, in sigma_net", g["apart"], ".1f")
    r.save("companion/ch35/expected/ds5_dose.txt")


if __name__ == "__main__":
    main()
