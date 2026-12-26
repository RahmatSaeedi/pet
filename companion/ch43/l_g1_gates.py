"""Lesson sec-ch43-g-gates: two Poisson streams at one gate; expected overlaps
l1 l2 (tau1 + tau2) against separate gates, checked by simulation (A-848).
Output: expected/l_g1_gates.txt"""
import numpy as np
import common as c
from common import Report, m


def simulate(l1, t1, l2, t2, hours, seed):
    """Simulated overlaps per hour: arrivals Poisson, each holds the gate for a
    fixed time (s); an overlap is a pair (clinical, industrial) in the gate together."""
    rng = np.random.default_rng(seed)
    n1 = rng.poisson(l1 * hours)
    n2 = rng.poisson(l2 * hours)
    a = np.sort(rng.uniform(0, hours * 3600, n1))
    b = np.sort(rng.uniform(0, hours * 3600, n2))
    # intervals [a, a+t1] and [b, b+t2] overlap iff a < b+t2 and b < a+t1
    lo = np.searchsorted(b, a - t2, side="right")
    hi = np.searchsorted(b, a + t1, side="left")
    return float((hi - lo).sum()) / hours


def main():
    t = c.m.reg("traffic")
    gs = c.m.gate_streams()
    l1, l2 = gs["lam_clin"], gs["lam_ind"]
    t1, t2 = t["clinical_gate_occupancy_s"], t["industrial_gate_occupancy_s"]
    r = Report()
    # [start: solve]
    per_h = c.m.overlaps_per_hour(l1, t1, l2, t2)
    peak = t["peak_hours_per_day"]
    per_year = per_h * peak * t["days_per_year"]
    rho1, rho2 = l1 * t1 / 3600.0, l2 * t2 / 3600.0
    # [end: solve]
    r.kv("persons entering per day (flow table)", gs["persons"], ".0f")
    r.kv("cars per day", gs["cars"], ".1f")
    r.kv("industrial arrivals per day", gs["industrial"], ".0f", f"({gs['trucks']} truck + {gs['maintenance']} maint + {gs['vans']} van + {gs['pickups']} pickup)")
    r.kv("clinical arrivals per peak hour", l1, ".2f")
    r.kv("industrial arrivals per window hour", l2, ".2f")
    r.kv("gate time clinical / industrial", f"{t1:.0f} / {t2:.0f}", "", "s")
    r.kv("overlaps per peak hour (formula)", per_h, ".4f")
    r.kv("overlaps per day (3 peak hours)", per_h * peak, ".3f")
    r.kv("overlaps per year", per_year, ".1f")
    r.kv("gate utilisation clinical", rho1, ".4f")
    r.kv("gate utilisation industrial", rho2, ".4f")
    r.kv("sum of utilisations", rho1 + rho2, ".4f")
    sims = [simulate(l1, t1, l2, t2, 2000, s) for s in range(5)]
    r.kv("simulation, 5 runs of 2000 h: mean", float(np.mean(sims)), ".4f")
    r.kv("simulation standard error", float(np.std(sims, ddof=1) / len(sims) ** 0.5), ".4f")
    r.line()
    r.kv("gate occupied if vehicles may stand together", 1 - np.exp(-(rho1 + rho2)), ".3f")
    for k, nm in ((1, "entry only"), (2, "both streams doubled")):
        rho = k * (rho1 + rho2)
        wq = k * (l1 * t1 ** 2 + l2 * t2 ** 2) / 3600.0 / (2 * (1 - rho))
        r.kv(f"one lane, {nm}: occupied / mean wait", f"{rho:.3f} / {wq:.1f} s")
    r.kv("separate gates: overlaps per hour", 0.0, ".1f")
    r.save(c.OUT + "l_g1_gates.txt")


if __name__ == "__main__":
    main()
