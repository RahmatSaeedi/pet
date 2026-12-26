"""WE 43-3 (D): logistics traffic and the vehicle count: daily movements at the
two gates, the peak hour, and the gate-sharing penalty (A-841, A-848, A-849).
Output: expected/we3_traffic.txt"""
import common as c
from common import Report, m


def main():
    t = c.m.reg("traffic")
    d = c.m.reg("delivery")
    gs = c.m.gate_streams()
    out, thalf = c.m.deliveries()
    r = Report()
    # [start: solve]
    clin_day = 2 * gs["cars"]                   # arrive and leave
    ind_day = 2 * gs["industrial"]
    peak_c = gs["lam_clin"] * 2        # arrivals + departures in the hour
    peak_i = gs["lam_ind"] * 2
    tc, ti = t["clinical_gate_occupancy_s"], t["industrial_gate_occupancy_s"]
    ovl = c.m.overlaps_per_hour(gs["lam_clin"], tc, gs["lam_ind"], ti)
    ovl_both = c.m.overlaps_per_hour(2 * gs["lam_clin"], tc,
                                     2 * gs["lam_ind"], ti)
    rho_arr = (gs["lam_clin"] * tc + gs["lam_ind"] * ti) / 3600.0
    # [end: solve]
    r.kv("cars per day (arrivals)", gs["cars"], ".1f")
    r.kv("clinical movements per day", clin_day, ".0f")
    r.kv("industrial arrivals per day", gs["industrial"], ".0f", f"({gs['trucks']} truck + {gs['maintenance']} maint + {gs['vans']} van + {gs['pickups']} pickup)")
    r.kv("industrial movements per day", ind_day, ".0f")
    r.kv("movements per day, both", clin_day + ind_day, ".0f")
    r.kv("peak clinical movements per hour", peak_c, ".1f")
    r.kv("peak industrial movements per hour", peak_i, ".1f")
    r.kv("overlaps per peak hour at a shared gate", ovl, ".3f")
    r.kv("overlaps per peak hour if exits also occupy the gate", ovl_both, ".3f")
    r.kv("gate utilisation, arrivals only", rho_arr, ".4f")
    r.kv("gate utilisation, arrivals and exits", 2 * rho_arr, ".4f")
    r.kv("industrial share of movements", ind_day / (clin_day + ind_day), ".3f")
    r.line()
    r.kv("vans: doses to ship", sum(h["n"] for h in out), "d")
    r.kv("vans: capacity per van", d["van_capacity_doses"], "d")
    r.kv("vans needed", sum(h["vans"] for h in out), "d")
    r.kv("vans needed if capacity were 6", sum(-(-h["n"] // 6) for h in out), "d")
    r.kv("sites within decay limit", sum(1 for h in out if h["ok"]), "d")
    r.save(c.OUT + "we3_traffic.txt")


if __name__ == "__main__":
    main()
