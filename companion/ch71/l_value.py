r"""Lessons g-tree and h-status: what the non-PET missions must earn for option C to pay its increment, in the units
the book already holds (FDG exam margins of Chapter 43 and therapy doses of Chapter 5), and which of the seven
criteria the book can measure per option.  The book holds NO market value for the reactor's other products (U-703),
so this program computes a REQUIREMENT, never a value.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_value.py"""
import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

life, capex, fixed = c.COSTS["lifetime_a"], c.COSTS["capex_M"], c.COSTS["fixed_opex_M"]
V = c.VOLUMES
margin = c.MARGIN43
therapy = float(c.FCR["therapy_doses_per_a"])
grid = list(c.A("pet_share_grid"))
r = Report()
r.kv("margin per FDG exam (Chapter 43)", margin, ".0f")
r.kv("therapy doses a year (Chapter 5 count)", therapy, ".0f")
r.line()
# [start: requirement]
def requirement(rate, share):
    """Annual money the non-PET missions must bring (Mcu/a) so that C
    costs no more than B: the reactor increment's annual cost, minus
    the part PET is charged."""
    inc = capex["C"] * 1e6 * m.crf(rate, life["C"]) + fixed["C"] * 1e6
    return (1.0 - share) * inc / 1e6
# [end: requirement]
rows = []
for rn, rt in c.RATES.items():
    for s in (0.0, 0.05):
        v = requirement(rt, s)
        rows.append([rn, s, v, v * 1e6 / margin, v * 1e6 / margin / V["catchment"], v * 1e6 / margin / V["network_y10"], v * 1e6 / therapy])
r.line("what the non-PET missions must bring per year for C to cost no more than B")
r.table(["rate", "share", "Mcu/a", "exams", "x catch", "x netw", "per therapy"], rows,
        ["", ".2f", ".3f", ".0f", ".1f", ".1f", ".0f"])
r.line()
v0 = requirement(c.RATES["ch5"], 0.0)
r.kv("requirement at rate ch5, share 0", v0, ".4f", "Mcu/a")
r.kv("catchment FDG margin at Chapter 43's figure", V["catchment"] * margin / 1e6, ".3f", "Mcu/a")
r.kv("network (year 10) FDG margin", V["network_y10"] * margin / 1e6, ".3f", "Mcu/a")
r.kv("requirement over the catchment FDG margin", v0 / (V["catchment"] * margin / 1e6), ".1f")
r.kv("requirement over the network FDG margin", v0 / (V["network_y10"] * margin / 1e6), ".1f")
r.kv("per therapy dose if therapy alone paid", v0 * 1e6 / therapy, ".0f", "cu")
r.kv("that over the FDG margin per exam", v0 * 1e6 / therapy / margin, ".0f")
r.line()
# [start: threshold]
net_margin = V["network_y10"] * margin / 1e6
catch_margin = V["catchment"] * margin / 1e6
rows = [[mult, 1.0 / mult] for mult in (1.25, 1.5, 2.0, 3.0, 5.0)]
# [end: threshold]
r.kv("network FDG margin over the requirement", net_margin / v0, ".4f")
r.kv("catchment FDG margin over the requirement", catch_margin / v0, ".4f")
lo5, hi5 = c.band(5)
for tag_, f_ in (("low", 1 + lo5), ("high", 1 + hi5)):
    inc_ = c.COSTS["capex_M"]["C"] * f_ * 1e6 * m.crf(c.RATES["ch5"], life["C"]) + fixed["C"] * 1e6
    r.kv(f"requirement at rate ch5, class 5 capex {tag_} corner", inc_ / 1e6, ".3f", "Mcu/a")
r.line("break-even probability p* = 1/m when the mission value is m x the need")
r.table(["m", "p*"], rows, [".2f", ".3f"])
r.line()
# the four mission shares of Chapter 69 (shares of the full cost under its five keys): read from its register
inc_low = requirement(c.RATES["ch68"], 0.0)
r.kv("requirement at rate ch68, share 0", inc_low, ".4f", "Mcu/a")
r.kv("the same at rate ch43", requirement(c.RATES["ch43"], 0.0), ".4f", "Mcu/a")
r.kv("high over low (rate alone)", v0 / inc_low, ".3f")
r.line()
# part of the lifecycle the book does hold: the reactor's decommissioning payment (Chapter 69 key at the Chapter 68 rate)
pay = c.ho(69, "fcr.decommissioning_payment_Mcu_per_a.at_rate_ch68")
r.kv("decommissioning payment, ch68 rate, Mcu/a", pay, ".4f")
r.kv("share of the increment at that rate", pay / inc_low, ".4f")
r.line()
# per-option quantities the book holds (read by name), to build the status table
r.kv("Ch 62 delivery chain, planned length, d", c.ho(62, "chain.length_days"), ".1f")
r.kv("Ch 62 mean length, random durations, d", c.ho(62, "chain.mean_length_days_random_durations"), ".3f")
r.kv("Ch 66 headcount to keep one post present", c.ho(66, "staff.headcount_for_one_present"), ".0f")
r.kv("Ch 66 headcount for three present", c.ho(66, "staff.headcount_for_three_present"), ".0f")
r.kv("Ch 66 planned outage, d/a", c.ho(66, "schedule.planned_outage_days_per_year"), ".3f")
r.kv("Ch 66 FDG available, one crew", c.ho(66, "chain.fdg_available_one_crew"), ".5f")
r.kv("Ch 66 reactor product avail., one crew", c.ho(66, "chain.reactor_product_available_one_crew"), ".5f")
r.kv("Ch 68 container volume at shutdown, m3", c.ho(68, "waste.container_volume_total_m3.shutdown"), ".2f")
r.kv("Ch 68 mass at shutdown, t", c.ho(68, "waste.mass_total_t.shutdown"), ".2f")
r.kv("Ch 68 years to gamma class C", c.ho(68, "clock.grid.years_to_gamma_class_C"), ".2f")
r.kv("Ch 43 maximum transit, min", c.ho(43, "delivery.max_transit"), ".2f")
if MAIN:
    r.save(c.out("l_value"))
    c.publish(val_req_ch5=v0, val_req_ch68=inc_low, val_req_ch43=requirement(c.RATES["ch43"], 0.0),
              val_over_catch=v0 / (V["catchment"] * margin / 1e6), val_over_network=v0 / (V["network_y10"] * margin / 1e6),
              val_per_therapy=v0 * 1e6 / therapy, val_fund_share=pay / inc_low, val_req_s5_ch5=requirement(c.RATES["ch5"], 0.05))
