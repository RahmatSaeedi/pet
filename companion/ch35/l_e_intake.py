"""Lesson sec-ch35-e-intake: intake, committed dose and the 50-year integral.
Output: expected/l_e_intake.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def toy_coefficient(mass_kg, phi_gamma):
    """Uniform whole-body, physical decay only, per Bq of F-18 taken in:
    Sv per Bq (all radiation w_R = 1, all tissue the same dose)."""
    p = c.f18()
    e_mev = (p["beta_frac"] * p["beta_mean_mev"]
             + phi_gamma * p["photons_per_decay"] * p["e_ph_mev"])
    return m.mean_whole_body_dose(1.0, p["t_half_s"], e_mev, mass_kg)
# [end: solve]


def main():
    par = data.reg("ch35.intake")
    r = Report()
    lo = toy_coefficient(par["body_mass_kg"], 0.0)
    hi = toy_coefficient(par["body_mass_kg"], 1.0)
    r.kv("toy e, positron only (Sv/Bq)", lo, ".3e")
    r.kv("toy e, all photons absorbed (Sv/Bq)", hi, ".3e")
    i_bq = par["intake_MBq"] * 1e6
    r.kv("intake (MBq)", par["intake_MBq"], ".1f")
    r.kv("committed dose, low (uSv)", lo * i_bq * 1e6, ".2f")
    r.kv("committed dose, high (uSv)", hi * i_bq * 1e6, ".2f")
    r.line()
    r.line("intake from air: C (Bq/m3) x breathing x time")
    intake = m.intake_from_air(1.0e6, par["breathing_m3_per_h"], par["occupancy_h"])
    r.kv("C = 1e6 Bq/m3, 0.25 h: intake (MBq)", intake / 1e6, ".3f")
    r.kv("C needed for the 2 MBq intake (Bq/m3)",
         i_bq / (par["breathing_m3_per_h"] * par["occupancy_h"]), ".3e")
    r.line()
    r.line("share of the 50-year integral inside the first year (T_eff = T_phys)")
    rows = []
    for n in ("F-18", "Ga-68", "Cu-64", "Lu-177", "Ge-68", "Sr-82"):
        try:
            td = data.half_life(n, "d")
        except Exception:
            continue
        rows.append([n, td, m.committed_fraction(td, 1.0), m.committed_fraction(td, 50.0)])
    r.table(["nuclide", "T (d)", "1 a", "50 a"], rows, ["", ".4g", ".4f", ".6f"])
    r.line()
    r.line("same, T_eff set by slow biological removal (T_eff = 10 000 d)")
    r.kv("share inside 1 year", m.committed_fraction(10000.0, 1.0), ".4f")
    r.kv("share inside 50 years", m.committed_fraction(10000.0, 50.0), ".4f")
    r.kv("first year over fifty years", m.committed_fraction(10000.0, 1.0) / m.committed_fraction(10000.0, 50.0), ".4f")
    r.line()
    r.line("published coefficients, workers, F-18 inhaled (GSR Part 3, Table III.2A)")
    q = data.reg("ch35pub.f18_worker_intake")
    r.table(["particle", "type", "Sv/Bq", "intake (uSv)", "over high toy"],
            [[size, typ, e, e * i_bq * 1e6, e / hi] for size, key in (("5 um", "inhalation_5um"), ("1 um", "inhalation_1um"))
             for typ, e in q[key].items()], ["", "", ".1e", ".0f", ".2f"])
    r.save("companion/ch35/expected/l_e_intake.txt")


if __name__ == "__main__":
    main()
