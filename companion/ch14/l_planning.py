"""Lessons sec-ch14-i-fuel and sec-ch14-i-isotopes.

(1) Fuel requirement: energy per year (benchmark cycle + teaching outage,
    A-263), U-235 destroyed per year, standard-element equivalents
    discharged per year for several discharge burnups, spent elements after
    the teaching storage time (A-271), sensitivity to the outage length.
(2) Isotope schedules: saturation fractions of the teaching Lu-177 and Mo-99
    irradiations (A-264), the trap flux change BOL -> EOL from Chapter 10's
    hand-over, decay during a whole outage, and the cost in excess
    reactivity of stretching the cycle to a whole number of weeks.
"""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report
from l_burnup import energy_inputs, units_table
from l_cycle import hrr_cycle, lrm_k_form


def fuel(e, u, cyc):
    g_year = cyc["mwd_year"] * e["g_bal"]
    rows = []
    bd10 = model.lrm_discharge(lrm_k_form()["b1"], 10)
    for bd in (40.0, 50.0, bd10, 60.0):
        per = bd / 100 * u["m235"]
        n = g_year / per
        rows.append([bd, per, model.mwd_per_element(bd, u["m235"], e["g_bal"]),
                     n, n * c.reg14("storage_years")])
    out = []
    for od in (3.0, 7.0, 14.0):
        py = 365.25 / (cyc["fpd"] + od)
        out.append([od, py, py * cyc["fpd"], py * u["step_mwd"] * e["g_bal"] / (
            0.5 * u["m235"])])
    return g_year, rows, out


def isotopes(cyc):
    s = c.reg14("isotope_schedule")
    lam_lu = model.lam(data.half_life("Lu-177", "s"))
    lam_mo = model.lam(data.half_life("Mo-99", "s"))
    sat_lu = model.activity_fraction(lam_lu, [(s["lu177_irr_d"] * model.DAY, True)])
    sat_mo = model.activity_fraction(lam_mo, [(s["mo99_irr_d"] * model.DAY, True)])
    h = c.handover()
    tb = h["anl.bol.phi2.trap_centre.axial_avg"]
    te = h["anl.eol.phi2.trap_centre.axial_avg"]
    out_d = cyc["outage"]
    dec_lu = math.exp(-lam_lu * out_d * model.DAY)
    dec_mo = math.exp(-lam_mo * out_d * model.DAY)
    period = cyc["fpd"] + out_d
    weeks = math.ceil(period / 7.0)
    extra_fpd = weeks * 7.0 - out_d - cyc["fpd"]
    return dict(s=s, sat_lu=sat_lu, sat_mo=sat_mo, tb=tb, te=te,
                dec_lu=dec_lu, dec_mo=dec_mo, period=period, weeks=weeks,
                extra_fpd=extra_fpd, extra_pcm=1e5 * cyc["slope"] * extra_fpd,
                lu_half_d=data.half_life("Lu-177", "h") / 24,
                mo_half_h=data.half_life("Mo-99", "h"),
                down_d=365.25 * (1 - cyc["cf"]))


def main():
    e = energy_inputs()
    u = units_table(e)
    cyc = hrr_cycle(e, u)
    g_year, rows, outs = fuel(e, u, cyc)
    r = Report()
    r.line("Fuel requirement of the teaching operating pattern")
    r.kv("energy per year", cyc["mwd_year"], ".0f", "MWd")
    r.kv("U-235 destroyed per MWd", e["g_bal"], ".4f", "g")
    r.kv("U-235 destroyed per year", g_year, ".0f", "g")
    r.table(["Bd %", "g per elem", "MWd per elem", "elements/a", "in 10 a"],
            rows, [".1f", ".1f", ".1f", ".2f", ".0f"])
    r.line("elements = standard-element equivalents (21 + 4 x 17/23 core)")
    r.line()
    r.line("Outage length (Bd 50 %)")
    r.table(["outage d", "cycles/a", "FPD/a", "elements/a"], outs,
            [".0f", ".3f", ".1f", ".2f"])
    r.save("companion/ch14/expected/l_fuel.txt")

    i = isotopes(cyc)
    r = Report()
    r.line("Isotope schedule against the operating cycle (teaching)")
    r.kv("Lu-177 half-life", i["lu_half_d"], ".3f", "d")
    r.kv("Mo-99 half-life", i["mo_half_h"], ".3f", "h")
    r.kv("Lu-177 saturation after 14 d", i["sat_lu"], ".4f")
    r.kv("Mo-99 saturation after 6 d", i["sat_mo"], ".4f")
    r.kv("trap centre phi2 BOL (ANL, axial avg)", i["tb"], ".4e")
    r.kv("trap centre phi2 EOL (ANL, axial avg)", i["te"], ".4e")
    r.kv("EOL/BOL", i["te"] / i["tb"], ".4f")
    r.kv("decay over one outage: Lu-177", i["dec_lu"], ".4f")
    r.kv("decay over one outage: Mo-99", i["dec_mo"], ".4f")
    r.kv("days per year without power", i["down_d"], ".1f", "d")
    r.kv("cycle + outage", i["period"], ".2f", "d")
    r.kv("next whole number of weeks", i["weeks"], "d")
    r.kv("extra full-power days needed", i["extra_fpd"], ".2f", "d")
    r.kv("extra excess reactivity needed", i["extra_pcm"], ".0f", "pcm")
    r.kv("ANL EOL excess (rods withdrawn)", 1e5 * cyc["re"], ".0f", "pcm")
    r.save("companion/ch14/expected/l_isotopes.txt")

    r = Report()
    r.line("Cost of a 1-day stop (activity at end, fraction of saturation)")
    r.line("removed: target out on the planned day; resumed: end delayed")
    rows = interruption_rows(i)
    r.table(["product", "T d", "ts d", "removed", "%", "resumed", "%",
             "check"], rows,
            ["", ".0f", ".0f", ".4f", ".1f", ".4f", ".1f", ".1e"])
    r.line("check = largest |closed form - segment by segment|")
    r.save("companion/ch14/expected/l_interrupt.txt")

    m = monitor(e, u)
    r = Report()
    r.line("Burnup monitors in one standard element at 50 % (lesson i-limits)")
    r.kv("energy, fissions", f"{m['mwd']:.1f} MWd, {m['fis']:.4e}", "")
    r.kv("cumulative yield Cs-137, Nd-148", f"{m['y_cs']:.5f}, {m['y_nd']:.5f}", "")
    r.kv("Cs-137 atoms (no decay)", m["n_cs"], ".4e")
    r.kv("Nd-148 atoms", m["n_nd"], ".4e")
    r.kv("Cs-137 half-life", m["t_cs"], ".2f", "a")
    r.kv("residence time (10 cycles + outages)", m["res_d"], ".0f", "d")
    r.kv("Cs-137 decayed during residence", m["lost"], ".4f")
    r.kv("Cs-137 activity after 180 d cooling", m["a_cs"], ".4e", "Bq")
    r.kv("  in TBq", m["a_cs"] / 1e12, ".2f", "TBq")
    r.save("companion/ch14/expected/l_monitor.txt")


def interruption_rows(i):
    """Loss of end-of-irradiation activity for a one-day stop, both cases,
    closed forms (model.loss_planned_day / loss_delayed_end) checked
    against model.activity_fraction segment by segment."""
    s = i["s"]
    lam_lu = math.log(2) / i["lu_half_d"]
    lam_mo = math.log(2) / (i["mo_half_h"] / 24)
    cases = [("Lu-177", lam_lu, float(s["lu177_irr_d"]), ts)
             for ts in (1.0, 7.0, 13.0)]
    cases.append(("Mo-99", lam_mo, float(s["mo99_irr_d"]), 5.0))
    rows = []
    for name, lam_, T, ts in cases:
        a = 1 - math.exp(-lam_ * T)
        dr = model.loss_planned_day(lam_, T, ts, 1.0)
        dd = model.loss_delayed_end(lam_, T, ts, 1.0)
        chk = max(abs(dr - model.loss_by_segments(lam_, T, ts, 1.0, False)),
                  abs(dd - model.loss_by_segments(lam_, T, ts, 1.0, True)))
        rows.append([name, T, ts, dr, 100 * dr / a, dd, 100 * dd / a, chk])
    return rows


def monitor(e, u):
    """Cs-137 and Nd-148 inventories of an element at 50 % burnup, U-235
    yields (Pu fissions neglected); Cs-137 decay during the residence time
    estimated with the fissions spread evenly over it."""
    mwd = model.mwd_per_element(50.0, u["m235"], e["g_bal"])
    fis = mwd * e["fpd"]
    y_cs = c.fy("U-235", "Cs-137")
    y_nd = c.fy("U-235", "Nd-148")
    lam = model.lam(data.half_life("Cs-137", "s"))
    cyc = hrr_cycle(e, u)
    res = 10 * (cyc["fpd"] + cyc["outage"]) * model.DAY
    keep = (1 - math.exp(-lam * res)) / (lam * res)     # mean survival
    cool = math.exp(-lam * float(c.reg14("cs137_measurement")["cooling_d"])
                    * model.DAY)
    n_cs = fis * y_cs
    return dict(mwd=mwd, fis=fis, y_cs=y_cs, y_nd=y_nd, n_cs=n_cs,
                n_nd=fis * y_nd, t_cs=data.half_life("Cs-137", "a"),
                res_d=res / model.DAY, lost=1 - keep,
                a_cs=lam * n_cs * keep * cool)


if __name__ == "__main__":
    main()
