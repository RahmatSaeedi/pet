"""Lesson sec-ch35-c-protect: weights and protection quantities.
Output: expected/l_c_protect.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def weights_check():
    w = data.reg("icrp103.w_T")
    groups = {}
    for t, v in w.items():
        groups.setdefault(v, []).append(t)
    total = m.sum_weights(w)
    return w, groups, total
# [end: solve]


def main():
    w, groups, total = weights_check()
    r = Report()
    r.line("ICRP 103 tissue weighting factors (Table 3)")
    for v in sorted(groups, reverse=True):
        r.line(f"w_T = {v:.2f}: {len(groups[v])} entries, subtotal {v*len(groups[v]):.2f}")
    r.kv("sum of all w_T", total, ".4f")
    r.line()
    h_bl = data.reg("dose_coeff.fdg_bladder_wall_icrp128") * 250.0     # mGy
    w60 = data.reg("dose_coeff.icrp60_wT_bladder")
    r.kv("FDG bladder wall dose, 250 MBq (mGy)", h_bl, ".1f")
    r.kv("bladder term, ICRP 60 w_T = 0.05 (mSv)", w60 * h_bl, ".3f")
    r.kv("bladder term, ICRP 103 w_T = 0.04 (mSv)", w["bladder"] * h_bl, ".3f")
    r.kv("ratio 103 / 60 for this term", w["bladder"] / w60, ".3f")
    r.line()
    wr = data.reg("icrp103.w_R")
    r.kv("1 mGy of photons -> equivalent (mSv)", m.equivalent_dose(wr["photons"], 1.0), ".1f")
    r.kv("1 mGy of alpha -> equivalent (mSv)",
         m.equivalent_dose(wr["alpha_fission_fragments_heavy_ions"], 1.0), ".1f")
    r.line()
    r.kv("uniform 10 mSv to every tissue: E (mSv)", m.uniform_effective_dose(w, 10.0), ".2f")
    r.kv("thyroid only, 10 mSv: E (mSv)", m.effective_dose(w, {"thyroid": 10.0}), ".2f")
    r.kv("lung only, 10 mSv: E (mSv)", m.effective_dose(w, {"lung": 10.0}), ".2f")
    r.kv("skin only, 10 mSv: E (mSv)", m.effective_dose(w, {"skin": 10.0}), ".2f")
    r.line()
    r.kv("mu_en/rho air at 511 keV (cm2/g)", c.muen_air_511(), ".5f")
    r.kv("mu_en/rho water at 511 keV (cm2/g)", c.muen_water_511(), ".5f")
    r.kv("soft-tissue dose per unit air kerma", c.tissue_over_air(), ".4f")
    r.line()
    for geo, name in (("AP", "from the front"), ("PA", "from the back"), ("ROT", "turning body"), ("LLAT", "from the left"), ("RLAT", "from the right"), ("ISO", "from all sides")):
        r.kv(f"effective dose per air kerma, {name} (Sv/Gy)", c.effective_per_kerma(geo), ".3f")
    r.kv("Hp(10) per air kerma, front (Sv/Gy)", c.hp10_per_kerma(), ".4f")
    r.line()
    r.line("one person facing 250 MBq at 1 m, four numbers per hour")
    k = m.point_rate(c.gamma_f18(), 250.0, 1.0)
    r.kv("air kerma (uGy)", k, ".1f")
    r.kv("absorbed dose of a small piece of tissue (uGy)", k * c.tissue_over_air(), ".1f")
    r.kv("effective dose (uSv)", k * c.effective_per_kerma(), ".1f")
    r.kv("badge, Hp(10) (uSv)", k * c.hp10_per_kerma(), ".1f")
    r.save("companion/ch35/expected/l_c_protect.txt")


if __name__ == "__main__":
    main()
