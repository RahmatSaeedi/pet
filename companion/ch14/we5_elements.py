"""WE 14-5 (D): annual fuel-element requirement of the HRR teaching
operating pattern, as an input to the spent-fuel storage count (Ch 55).

Energy per year from the benchmark cycle and the teaching outage (A-263);
U-235 destroyed per year; standard-element equivalents discharged per year
at the discharge burnup of the benchmark map (50 %); the split into
standard and control elements in proportion to their U-235 in the core;
the count accumulated over the teaching storage time (A-271).
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report
from l_burnup import energy_inputs, units_table
from l_cycle import hrr_cycle


# [start: solve]
def solve(bd: float = 50.0, outage_d: float | None = None):
    e = energy_inputs()
    u = units_table(e)
    cyc = hrr_cycle(e, u)
    if outage_d is not None:
        cyc["per_year"] = 365.25 / (cyc["fpd"] + outage_d)
        cyc["mwd_year"] = cyc["per_year"] * u["step_mwd"]
    g_year = cyc["mwd_year"] * e["g_bal"]
    eq_year = g_year / (bd / 100 * u["m235"])      # standard equivalents
    n_s = float(data.reg("hrr.n_standard"))
    n_c = float(data.reg("hrr.n_control"))
    frac_c = c.control_fraction()                  # 17/23
    share_c = n_c * frac_c / c.equivalent_elements()
    std = eq_year * (1 - share_c)
    ctl = eq_year * share_c / frac_c
    years = float(c.reg14("storage_years"))
    return dict(mwd=cyc["mwd_year"], g=g_year, eq=eq_year, std=std, ctl=ctl,
                phys=std + ctl, years=years, store=(std + ctl) * years,
                share_c=share_c, frac_c=frac_c, n_s=n_s, n_c=n_c,
                per_year=cyc["per_year"])
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 14-5: fuel elements per year (teaching pattern, Bd 50 %)")
    r.kv("energy per year", s["mwd"], ".0f", "MWd")
    r.kv("U-235 destroyed per year", s["g"], ".0f", "g")
    r.kv("standard-element equivalents/a", s["eq"], ".2f")
    r.kv("control share of core U-235", s["share_c"], ".4f")
    r.kv("standard elements per year", s["std"], ".2f")
    r.kv("control elements per year", s["ctl"], ".2f")
    r.kv("physical elements per year", s["phys"], ".2f")
    r.kv("storage time (teaching)", s["years"], ".0f", "a")
    r.kv("elements in storage after it", s["store"], ".0f")
    r.line()
    rows = []
    for bd in (40.0, 50.0, 60.0):
        for od in (3.0, 7.0, 14.0):
            x = solve(bd, od)
            rows.append([bd, od, x["phys"], x["store"]])
    r.table(["Bd %", "outage d", "elements/a", "in storage"], rows,
            [".0f", ".0f", ".2f", ".0f"])
    r.save("companion/ch14/expected/we5_elements.txt")


if __name__ == "__main__":
    main()
