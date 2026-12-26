"""WE 27-1 (A): Mo-99 activity per fission rate."""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    lam, y = c.LAM_MO, c.Y_MO
    f_rate = 1.0e15                  # fissions per second (teaching)
    t_s = float(data.reg("ch27.irradiation_days")) * 86400.0
    sat = f_rate * y                      # atoms per second produced
    a_sat = sat                           # Bq at saturation (A = lam N = F Y)
    frac = model.saturation_fraction(lam, t_s)
    a_eob = model.activity_growth(f_rate, y, lam, t_s)
    n_eob = a_eob / lam
    unc = model.yield_unc("Mo-99") / y            # relative, 1 sigma
    y_jeff = c.ND["fission_yields"]["U-235"]["Mo-99"]["jeff311_cum"]
    a_jeff = f_rate * float(y_jeff) * frac
    a_ind = f_rate * model.yield_ind("Mo-99") * frac
    arr = model.arrival_fraction("mo99", t_s)
    return dict(f=f_rate, y=y, lam=lam, t=t_s, frac=frac, a_sat=a_sat,
                a_eob=a_eob,
                n=n_eob, unc=unc, a_jeff=a_jeff, a_ind=a_ind, arr=arr)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 27-1: Mo-99 activity at the end of irradiation")
    r.kv("fission rate F", s["f"], ".3e", "1/s")
    r.kv("equivalent fission power", s["f"] / c.FPJ / 1000.0, ".2f", "kW")
    r.kv("cumulative yield Y (U-235)", s["y"], ".6f")
    r.kv("lambda", s["lam"], ".4e", "1/s")
    r.kv("irradiation time", s["t"] / 86400.0, ".1f", "d")
    r.kv("1 - exp(-lambda T)", s["frac"], ".5f")
    r.kv("saturation activity F Y", s["a_sat"], ".4e", "Bq")
    r.kv("A at EOB", s["a_eob"], ".4e", "Bq")
    r.kv("A at EOB", s["a_eob"] / c.CI, ".1f", "Ci")
    r.kv("atoms of Mo-99 at EOB", s["n"], ".4e")
    r.kv("mass of Mo-99 at EOB", s["n"] * 98.9077 / model.avogadro() * 1e6, ".3f", "ug")
    r.kv("A per unit F (Bq per fission/s)", s["a_eob"] / s["f"], ".4e")
    r.line()
    r.kv("relative yield uncertainty (1 sigma)", s["unc"] * 100, ".2f", "%")
    r.kv("A with JEFF-3.1.1 yield", s["a_jeff"] / c.CI, ".1f", "Ci")
    r.kv("A if only the independent yield counted", s["a_ind"] / c.CI, ".2f", "Ci")
    r.kv("chain correction (arrival fraction)", s["arr"], ".5f")
    r.save("companion/ch27/expected/we1_activity.txt")


if __name__ == "__main__":
    main()
