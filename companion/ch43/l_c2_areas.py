"""Lesson sec-ch43-c-areas: from an annual-dose trigger to a dose-rate trigger
and a patient source (A-845). Output: expected/l_c2_areas.txt"""
import common as c
from common import Report, m


def rate_trigger(limit_mSv, hours, T=1.0):
    """Dose rate (uSv/h) that accumulates `limit_mSv` in `hours` at occupancy T."""
    return limit_mSv * 1000.0 / (hours * T)


def main():
    d = c.m.reg("rad_designation")
    g = c.m.published(32, "gammaK.F-18")          # uGy m2/(MBq h), Chapter 32
    f_hi = c.m.published(32, "patient.self_shield_factor.comparator_implied")   # UPPER member
    f_lo = c.m.published(32, "patient.self_shield_factor.uncollided_lower")     # LOWER member
    r = Report()
    r.kv("occupancy h/a", d["occupancy_hours_per_a"], ".0f")
    # [start: solve]
    h = d["occupancy_hours_per_a"]
    rows = []
    for name, lim in (("controlled", d["controlled_mSv_per_a"]),
                      ("supervised", d["supervised_mSv_per_a"]),
                      ("public constraint", d["public_constraint_mSv_per_a"])):
        rates = [rate_trigger(lim, h, T) for T in (1.0, 0.5, 0.25)]
        rows.append([name, lim] + rates)
    # [end: solve]
    r.table(["trigger", "mSv/a", "T=1", "T=0.5", "T=0.25"], rows,
            ["", ".2f", ".3f", ".3f", ".3f"])
    r.line("(columns T: dose rate in uSv/h at which the annual trigger is reached)")
    r.line()
    act = 250.0
    r.kv("Gamma F-18 (Ch 32) uGy m2/(MBq h)", g, ".4f")
    r.kv("patient ratio, lower member (Ch 32)", f_lo, ".4f")
    r.kv("patient ratio, upper member (Ch 32)", f_hi, ".4f")
    r.kv("patient activity MBq", act, ".0f")
    rows = []
    for dist in (0.5, 1.0, 2.0, 4.0, 8.0):
        bare = g * act / dist ** 2
        rows.append([dist, bare, bare * f_lo, bare * f_hi])
    r.table(["r m", "bare uGy/h", "pat. low", "pat. high"], rows, [".1f", ".2f", ".2f", ".2f"])
    r.line("(patient columns: uSv/h read as uGy/h x the ratio; see the lesson)")
    t3 = rate_trigger(d["controlled_mSv_per_a"], h)
    r.kv("r where patient rate = controlled trigger, low", (g * act * f_lo / t3) ** 0.5, ".2f", "m")
    r.kv("r where patient rate = controlled trigger, high", (g * act * f_hi / t3) ** 0.5, ".2f", "m")
    r.line()
    pas = c.m.published(34, "transport.corridor_pass_dose")     # uSv per pass
    n_pass = 18 * c.data.reg("campus.work_days")
    r.kv("dose per pass (Chapter 34), uSv", pas, ".5f")
    r.kv("passes per year (18 patients/d)", n_pass, ".0f")
    r.kv("annual dose from passes", pas * n_pass, ".2f", "uSv")
    r.kv("as share of the 0.3 mSv/a constraint", pas * n_pass / (1000 * d["public_constraint_mSv_per_a"]), ".3f")
    r.kv("patient rate at 1 m / controlled trigger, low", g * act * f_lo / t3, ".2f")
    r.kv("patient rate at 1 m / controlled trigger, high", g * act * f_hi / t3, ".2f")
    r.save(c.OUT + "l_c2_areas.txt")


if __name__ == "__main__":
    main()
