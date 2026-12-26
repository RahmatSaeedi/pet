"""Lesson sec-ch35-d-release: the inverse problem of time and distance near a
source that decays: how long until the remaining dose reaches a stated value.
Arithmetic only, no criterion for the release of a patient. Output: expected/l_d_release.txt"""
import math
import common as c
from common import Report, m, data


# [start: solve]
def episode_dose(g, a_mbq, tau, t_rel_h, r_m, occ, self_att):
    """Effective dose (uSv, field from the front) from t_rel to infinity."""
    d0 = g * a_mbq * tau / r_m ** 2 * occ * self_att * c.effective_per_kerma()
    return d0 * math.exp(-t_rel_h / tau)


def min_delay_h(g, a_mbq, tau, r_m, occ, self_att, target_uSv):
    """Shortest release delay (h) that keeps the episode dose at the target;
    zero when no wait is needed."""
    d0 = episode_dose(g, a_mbq, tau, 0.0, r_m, occ, self_att)
    return max(0.0, tau * math.log(d0 / target_uSv))
# [end: solve]


def main():
    g, fam = c.gamma_f18(), data.reg("ch35.family")
    tau = m.tau_h(c.f18()["t_half_h"])
    a0 = data.reg("fdg.admin_activity_MBq")
    tg = data.reg("ch35.release_targets")
    occ, fs = fam["occupancy"], c.patient_factor()
    r = Report()
    r.kv("tau (h)", tau, ".4f")
    r.kv("no-wait dose, a quarter of the time, body counted, 1 m (uSv)",
         episode_dose(g, a0, tau, 0.0, 1.0, occ, fs), ".2f")
    r.kv("no-wait dose, reference case (uSv)",
         episode_dose(g, a0, tau, 0.0, 1.0, 1.0, 1.0), ".2f")
    r.line()
    r.line("shortest release delay (min) for a target, 1 m, 250 MBq")
    rows = []
    for tgt in tg["targets_uSv"]:
        ref = min_delay_h(g, a0, tau, 1.0, 1.0, 1.0, tgt) * 60.0
        teach = min_delay_h(g, a0, tau, 1.0, occ, fs, tgt) * 60.0
        rows.append([tgt, ref, teach])
    r.table(["target (uSv)", "reference (min)", "teaching (min)"], rows,
            [".0f", ".1f", ".1f"])
    r.line()
    d10 = min_delay_h(g, a0, tau, 1.0, 1.0, 1.0, 10.0)
    d1 = min_delay_h(g, a0, tau, 1.0, 1.0, 1.0, 1.0)
    r.kv("delay for 1 uSv target, reference (min)", d1 * 60.0, ".1f")
    r.kv("extra delay for a 10x lower target (min)", (d1 - d10) * 60.0, ".1f")
    r.kv("tau ln 10 (min)", tau * math.log(10.0) * 60.0, ".1f")
    r.save("companion/ch35/expected/l_d_release.txt")


if __name__ == "__main__":
    main()
