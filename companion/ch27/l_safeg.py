"""Material balance: U-235 leaves the book by fission and by capture."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve(t_d: float | None = None, delay_h: float | None = None):
    t_d = float(data.reg("ch27.irradiation_days")) if t_d is None else t_d
    if delay_h is None:
        delay_h = float(data.reg("ch27.eob_to_eop_hours"))
    from l_sixday import cost
    a_eop, a_eob, f, p_mw, g = cost(c.DEMAND_WEEK, t_d, delay_h)
    m5 = c.molar("U-235")
    g_batch = g                      # U-235 fissioned per weekly batch
    g_year = g_batch * 52.0
    return dict(f=f, p=p_mw, g_batch=g_batch, g_year=g_year,
                a_eob=a_eob, m5=m5)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Lesson 14: U-235 fissioned to meet the world's weekly demand")
    r.kv("fission rate in the targets", s["f"], ".3e", "1/s")
    r.kv("fission power in the targets", s["p"], ".3f", "MW")
    r.kv("U-235 fissioned per weekly batch", s["g_batch"], ".2f", "g")
    r.kv("U-235 fissioned per year (52 batches)", s["g_year"] / 1000.0, ".3f", "kg")
    r.line()
    r.line("Worked balance with all five terms (teaching inputs, kg of U-235)")
    p_mw, days = 10.0, 40.0                                 # (c) teaching values
    mwd = p_mw * days
    fis_kg = mwd * model.mass_fissioned_g(
        model.fission_rate(1e6, c.FPJ) * 86400.0, s["m5"]) / 1000.0
    xs = c.ND["neutron_xs"]["nuclides"]["U-235"]
    alpha = float(xs["sigma_g"]["value"]) / float(xs["sigma_f"]["value"])
    cap_kg = alpha * fis_kg
    begin, rec, ship = 20.0, 2.0, 1.0
    book = begin + rec - ship - fis_kg - cap_kg
    r.kv("fission power x time (teaching)", mwd, ".2f", "MWd")
    r.kv("capture-to-fission ratio of U-235", alpha, ".4f")
    r.kv("begin", begin, ".5f", "kg")
    r.kv("+ receipts", rec, ".5f", "kg")
    r.kv("- shipments", ship, ".5f", "kg")
    r.kv("- fissioned", fis_kg, ".5f", "kg")
    r.kv("- captured (to U-236)", cap_kg, ".5f", "kg")
    r.kv("= book closing inventory", book, ".5f", "kg")
    r.kv("grams fissioned per MWd", fis_kg * 1000.0 / mwd, ".4f", "g")
    r.kv("book too high if fission and capture were left out",
         (begin + rec - ship - book) * 1000.0, ".0f", "g")
    r.save("companion/ch27/expected/l_safeg.txt")


if __name__ == "__main__":
    main()
