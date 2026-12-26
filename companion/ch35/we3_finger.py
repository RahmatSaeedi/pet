"""WE 35-3 (A): photon dose to the fingers per GBq handled.
Output: expected/we3_finger.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def finger_per_gbq(g, par, shield_T=1.0):
    a = par["activity_per_syringe_MBq"]
    L, d = par["liquid_column_cm"] / 100.0, par["finger_distance_cm"] / 100.0
    line = m.line_rate(g, a, L, d) * shield_T          # uGy/h, one syringe
    point = m.point_rate(g, a, d) * shield_T
    per_syringe = line * par["seconds_per_syringe"] / 3600.0       # uGy
    per_gbq = per_syringe * 1000.0 / a        # uGy per GBq
    return line, point, per_syringe, per_gbq
# [end: solve]


def main():
    g = c.gamma_f18()
    par = data.reg("ch35.finger_handling")
    r = Report()
    line, point, ps, pg = finger_per_gbq(g, par)
    r.kv("line-source rate, one syringe (mGy/h)", line / 1000, ".1f")
    r.kv("point-source rate (mGy/h)", point / 1000, ".1f")
    r.kv("point / line", point / line, ".3f")
    r.kv("kerma per syringe handling (mGy)", ps / 1000, ".4f")
    r.kv("dose per GBq handled (mGy/GBq)", pg / 1000, ".4f")
    lim = par["ring_limit_basis_mSv_per_a"]
    gmax = lim / (pg / 1000)
    r.kv("GBq/a that reaches 500 mSv/a (one person)", gmax, ".0f")
    n_pat = data.reg("pet.scanners") * int(data.reg("pet.day_hours") * data.reg("pet.availability") * 60 / data.reg("pet.slot_min"))
    per_day = n_pat * data.reg("fdg.admin_activity_MBq") / 1000.0
    r.kv("dispensed per year (GBq)", per_day * data.reg("campus.work_days"), ".0f")
    r.kv("dispensed / reaching-500", per_day * data.reg("campus.work_days") / gmax, ".3f")
    r.line()
    t = par["shield_transmission"]
    _, _, ps2, pg2 = finger_per_gbq(g, par, t)
    r.kv("with shield transmission 0.01: mGy/GBq", pg2 / 1000, ".5f")
    r.kv("GBq/a reaching 500 mSv/a", lim / (pg2 / 1000), ".0f")
    r.line()
    r.line("sensitivity of dose/GBq to the finger distance")
    for dcm in (1.0, 1.5, 2.0, 3.0):
        p2 = dict(par)
        p2["finger_distance_cm"] = dcm
        r.kv(f"d = {dcm:.1f} cm (mGy/GBq)", finger_per_gbq(g, p2)[3] / 1000, ".4f")
    r.save("companion/ch35/expected/we3_finger.txt")


if __name__ == "__main__":
    main()
