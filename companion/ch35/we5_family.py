"""WE 35-5 (A): dose to a family member after discharge of an FDG patient.
Output: expected/we5_family.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def episode(g, a_inj, t_rel_min, r_m, occ, self_att, th):
    """Effective dose (uSv, from the front) from t_rel to infinity at r."""
    d_inf = (m.integrated_dose(g, a_inj, th, r_m, t_rel_min / 60.0, None)
             * c.effective_per_kerma())
    return d_inf * occ * self_att, d_inf
# [end: solve]


def main():
    g, th = c.gamma_f18(), c.f18()["t_half_h"]
    fam = data.reg("ch35.family")
    a = data.reg("fdg.admin_activity_MBq")
    r = Report()
    ar = a * m.decay_factor(th, fam["release_after_min"] / 60.0)
    r.kv("activity at release (MBq)", ar, ".1f")
    teach, upper = episode(g, a, fam["release_after_min"], fam["distance_m"],
                           fam["occupancy"], c.patient_factor(), th)
    r.kv("reference: occupancy 1, no body (uSv)", upper, ".1f")
    r.kv("teaching case: a quarter of the time, body counted (uSv)", teach, ".1f")
    r.kv("teaching / reference", teach / upper, ".3f")
    car = fam["carer_per_episode_mSv"] * 1000.0
    pub = fam["public_per_a_mSv"] * 1000.0
    r.kv("reference / carer constraint 5 mSv", upper / car, ".4f")
    r.kv("teaching / carer constraint", teach / car, ".5f")
    r.kv("reference / public 1 mSv per year", upper / pub, ".4f")
    r.kv("episodes to reach 1 mSv (reference)", pub / upper, ".1f")
    r.kv("episodes to reach 1 mSv (teaching)", pub / teach, ".1f")
    r.line()
    r.line("reference case by distance and release time (uSv)")
    rows = []
    for rt in (60, 100, 180, 360):
        rows.append([rt] + [episode(g, a, rt, d, 1.0, 1.0, th)[0] for d in (0.5, 1.0, 2.0)])
    r.table(["release (min)", "0.5 m", "1 m", "2 m"], rows, ["d", ".1f", ".1f", ".1f"])
    r.line()
    tau_ratio = data.half_life("Lu-177", "h") / th
    r.kv("tau ratio Lu-177 / F-18 (integral per unit Gamma A)", tau_ratio, ".1f")
    r.save("companion/ch35/expected/we5_family.txt")


if __name__ == "__main__":
    main()
