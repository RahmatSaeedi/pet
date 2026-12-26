"""WE 35-4 (A): committed dose from an illustrative intake of F-18.
Output: expected/we4_intake.txt"""
import common as c
from common import Report, m, data
import l_e_intake as li


# [start: solve]
def committed(intake_bq, mass_kg):
    lo = li.toy_coefficient(mass_kg, 0.0)
    hi = li.toy_coefficient(mass_kg, 1.0)
    return lo * intake_bq, hi * intake_bq
# [end: solve]


def main():
    par = data.reg("ch35.intake")
    lim = data.reg("icrp103.limits_planned")["occupational_effective_mSv_per_a_avg5"]
    i_bq = par["intake_MBq"] * 1e6
    lo, hi = committed(i_bq, par["body_mass_kg"])
    r = Report()
    r.kv("intake (MBq)", par["intake_MBq"], ".2f")
    r.kv("committed dose, low bound (mSv)", lo * 1e3, ".4f")
    r.kv("committed dose, high bound (mSv)", hi * 1e3, ".4f")
    r.kv("high / low", hi / lo, ".2f")
    r.kv("high bound / 20 mSv", hi * 1e3 / lim, ".5f")
    cE = data.reg("dose_coeff.fdg_icrp128")
    r.kv("same activity injected as FDG, ICRP 128 (mSv)", cE * par["intake_MBq"], ".4f")
    r.kv("FDG value inside [low, high]?",
         "yes" if lo * 1e3 <= cE * par["intake_MBq"] <= hi * 1e3 else "no", "")
    q = data.reg("ch35pub.f18_worker_intake")["inhalation_5um"]
    r.kv("published, inhaled, 5 um, F to S (uSv)", f"{min(q.values()) * i_bq * 1e6:.0f}  {max(q.values()) * i_bq * 1e6:.0f}", "")
    r.kv("published over the high bound", f"{min(q.values()) * i_bq / hi:.2f}  {max(q.values()) * i_bq / hi:.2f}", "")
    r.line()
    r.line("sensitivity: body mass 60 / 75 / 90 kg, high bound (mSv)")
    for mk in (60.0, 75.0, 90.0):
        r.kv(f"  {mk:.0f} kg", committed(i_bq, mk)[1] * 1e3, ".4f")
    r.line()
    r.line("air concentration that gives the intake in 15 min (Bq/m3)")
    r.kv("C", i_bq / (par["breathing_m3_per_h"] * par["occupancy_h"]), ".3e")
    r.save("companion/ch35/expected/we4_intake.txt")


if __name__ == "__main__":
    main()
