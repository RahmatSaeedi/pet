"""Lesson sec-ch35-e-coeff: patient dose per study from the published
coefficients of the register (Chapter 2 group dose_coeff) and the effect of
the weighting basis. Output: expected/l_e_coeff.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def per_study():
    plan = data.reg("dose_coeff.planning_MBq")
    pairs = [("FDG", "fdg_icrp128", "fdg"),
             ("PSMA-11", "ga68_psma11", "ga68_psma11"),
             ("DCFPyL", "f18_dcfpyl", "f18_dcfpyl"),
             ("Ga-68 DOTATATE", "ga68_dotatate", "ga68_dotatate"),
             ("Cu-64 DOTATATE", "cu64_dotatate", "cu64_dotatate"),
             ("Rb-82", "rb82_icrp128", "rb82")]
    rows = []
    for name, ck, ak in pairs:
        cE = data.reg("dose_coeff." + ck)
        rows.append([name, cE, plan[ak], cE * plan[ak]])
    return rows
# [end: solve]


def main():
    r = Report()
    rows = per_study()
    r.table(["tracer", "mSv/MBq", "MBq", "E (mSv)"], rows, ["", ".4f", ".0f", ".2f"])
    r.line()
    a = 250.0
    for key, label in (("fdg_icrp128", "ICRP 128 (ICRP 60 w_T)"),
                       ("fdg_revised_icrp103", "revised model, ICRP 103"),
                       ("fdg_andersson_icrp103", "Andersson 2014, ICRP 103")):
        cE = data.reg("dose_coeff." + key)
        r.kv(f"FDG {label}", cE * a, ".2f", "mSv")
    base = data.reg("dose_coeff.fdg_icrp128")
    r.kv("revised 103 / ICRP 128", data.reg("dose_coeff.fdg_revised_icrp103") / base, ".3f")
    r.kv("Andersson 103 / ICRP 128", data.reg("dose_coeff.fdg_andersson_icrp103") / base, ".3f")
    d_bl = data.reg("dose_coeff.fdg_bladder_wall_icrp128") * a
    w60, w103 = data.reg("dose_coeff.icrp60_wT_bladder"), data.reg("icrp103.w_T")["bladder"]
    r.kv("bladder term with ICRP 60, of E (mSv)", f"{w60 * d_bl:.3f}  {base * a:.2f}", "")
    r.kv("E if only the bladder weight changes (mSv)", base * a - (w60 - w103) * d_bl, ".2f")
    r.line()
    per_day = int(data.reg("pet.day_hours") * data.reg("pet.availability") * 60
                  / data.reg("pet.slot_min"))
    n_year = data.reg("pet.scanners") * per_day * data.reg("campus.work_days")
    r.kv("studies per year (Ch 1 capacity)", n_year, ".0f")
    r.kv("collective dose if all FDG 250 MBq (person-Sv)",
         n_year * base * a / 1000.0, ".2f")
    for nm, act in (("250 MBq", 250.0), ("200 MBq", 200.0)):
        r.kv(f"5000 studies of {nm}, Kamp (person-Sv)", 5000 * data.reg("dose_coeff.fdg_revised_icrp103") * act / 1000.0, ".2f")
    r.save("companion/ch35/expected/l_e_coeff.txt")


if __name__ == "__main__":
    main()
