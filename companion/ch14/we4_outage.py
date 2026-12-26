"""WE 14-4 (E): an unplanned shutdown during the cycle and the Lu-177 and
Mo-99 irradiations (teaching values A-264, A-269).

For a trip at the fraction f of the cycle (full-power time f x 40.14 d):
(1) the excess reactivity left, linear between the ANL BOL and EOL values
    (rods withdrawn; temperature and power defects not included);
(2) the xenon overshoot after a shutdown from equilibrium at the ANL BOL
    core-average flux, with the worth in the core (W_CORE x the one-group
    worth, lesson sec-ch14-d-worth), and the interval in which it exceeds
    the excess left (model.dead_time); the downtime is the repair time, or the
    end of that interval if the repair ends inside it;
(3) the activity of the Lu-177 (days 0-14) and Mo-99 (days 16-22) targets
    at the end of irradiation, relative to an uninterrupted irradiation, if
    the irradiation is resumed after the downtime, or if the target is
    taken out at the trip; outage cost of the extra downtime.
This is physics with teaching values, not an operating rule.
"""
from __future__ import annotations

import math

import common as c
from common import data, model
from homayoun.report import Report
from l_burnup import energy_inputs, units_table
from l_coreworth import W_CORE
from l_cycle import hrr_cycle


def xenon_setup():
    xe = c.xenon()
    phi = c.anl_flux("bol")[2]
    i0, x0 = xe.equilibrium(1.0, phi)
    rho_eq = W_CORE * abs(model.worth_equilibrium(
        xe.gp + xe.gx, c.nu_u235(), phi, model.phi_x(xe.lx, xe.sx)))
    return xe, i0, x0, rho_eq


def downtime(rho_ex, repair_s, xe, i0, x0, rho_eq):
    """Downtime (s) and the blocked interval (t_on, t_off) in seconds."""
    allowed = 1.0 + rho_ex / rho_eq            # X/X0 that the excess can hold
    t_on, t_off = model.dead_time(i0, x0, xe.lp, xe.lx, allowed)
    if t_off == 0.0 or repair_s < t_on or repair_s >= t_off:
        return repair_s, (t_on, t_off)
    return t_off, (t_on, t_off)


def peak_of(xe, i0, x0):
    """Time (s) and height X_max/X0 of the xenon peak after a shutdown."""
    peak_t = model.xe_peak_time(i0, x0, xe.lp, xe.lx)
    peak = float(model.xe_after_shutdown(i0, x0, xe.lp, xe.lx, peak_t)) / x0
    return peak_t, peak


def target_ratio(lam, t_irr, start, t_trip, down):
    """(resume, take-out) activity at end of irradiation / uninterrupted."""
    full = model.activity_fraction(lam, [(t_irr, True)])
    tau = t_trip - start
    if tau <= 0.0 or tau >= t_irr:
        return None
    resume = model.activity_fraction(lam, [(tau, True), (down, False),
                                           (t_irr - tau, True)])
    out = model.activity_fraction(lam, [(tau, True)])
    return resume / full, out / full


# [start: solve]
def solve():
    e = energy_inputs()
    cyc = hrr_cycle(e, units_table(e))
    trip, sch, val = (c.reg14(k) for k in ("trip_case", "isotope_schedule",
                                           "supply_value"))
    xe, i0, x0, rho_eq = xenon_setup()
    repair = trip["repair_h"] * model.HOUR
    lam_lu, lam_mo = (model.lam(data.half_life(n, "s"))
                      for n in ("Lu-177", "Mo-99"))
    rows = []
    for f in trip["fractions"]:
        t_trip = f * cyc["fpd"] * model.DAY
        rho_ex = cyc["rb"] - f * (cyc["rb"] - cyc["re"])
        d, (t_on, t_off) = downtime(rho_ex, repair, xe, i0, x0, rho_eq)
        lu = target_ratio(lam_lu, sch["lu177_irr_d"] * model.DAY,
                          sch["lu177_start_d"] * model.DAY, t_trip, d)
        mo = target_ratio(lam_mo, sch["mo99_irr_d"] * model.DAY,
                          sch["mo99_start_d"] * model.DAY, t_trip, d)
        cost = val["outage_cost_eur_per_d"] * (d - repair) / model.DAY
        rows.append(dict(f=f, day=t_trip / model.DAY, rho_ex=rho_ex,
                         t_on=t_on, t_off=t_off, down=d, lu=lu, mo=mo,
                         cost=cost))
    peak_t, peak = peak_of(xe, i0, x0)
    return dict(rows=rows, rho_eq=rho_eq, peak_t=peak_t, peak=peak,
                repair=repair, val=val, cyc=cyc)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("WE 14-4: unplanned shutdown during the cycle (teaching values)")
    r.kv("equilibrium xenon worth in the core (BOL flux)", 1e5 * s["rho_eq"], ".0f", "pcm")
    r.kv("xenon peak after shutdown", s["peak_t"] / model.HOUR, ".2f", "h")
    r.kv("peak overshoot", 1e5 * s["rho_eq"] * (s["peak"] - 1), ".0f", "pcm")
    r.kv("repair time", s["repair"] / model.HOUR, ".1f", "h")
    r.line()
    r.line("excess left and the xenon-blocked interval after the trip")
    r.table(["f", "day", "rho_ex pcm", "blocked h", "downtime h", "extra cost"],
            [[x["f"], x["day"], 1e5 * x["rho_ex"],
              (f"{x['t_on'] / 3600:.1f}-{x['t_off'] / 3600:.1f}"
               if x["t_off"] > 0 else "none"),
              x["down"] / 3600, x["cost"]] for x in s["rows"]],
            [".1f", ".1f", ".0f", "s", ".1f", ".0f"])
    r.line("extra cost: EUR of downtime beyond the repair (teaching)")
    r.line()
    r.line("activity at end of irradiation / uninterrupted (resume, out)")
    rows = []
    for x in s["rows"]:
        for name, v in (("Lu-177", x["lu"]), ("Mo-99", x["mo"])):
            if v is not None:
                rows.append([x["f"], name, v[0], v[1]])
    r.table(["f", "target", "resume", "take out"], rows,
            [".1f", "s", ".4f", ".4f"])
    r.kv("Lu-177 doses per batch (teaching)", s["val"]["lu_doses_per_batch"], "d")
    r.save("companion/ch14/expected/we4_outage.txt")


if __name__ == "__main__":
    main()
