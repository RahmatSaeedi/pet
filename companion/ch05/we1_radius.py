"""WE 5-1 (A): delivery radius versus half-life (eq-ch05-radius).

For each PET nuclide: the longest transport time and the road radius at
which the whole chain EOB -> injection stays within an overfill limit
F_max (2, 3 and 5), with the nuclide's own process time to dispatch and a
fixed wait before injection. Also the radius at the IAEA 4 h road limit.
"""
from __future__ import annotations

from common import data, model
from homayoun.report import Report, write_csv

NUC = ["N-13", "C-11", "Ga-68", "F-18", "Cu-64", "Zr-89", "I-124"]


# [start: solve]
def solve():
    v = data.reg("route.road_speed_kmh")
    wait = data.reg("route.wait_before_injection_min")
    proc = data.reg("route.process_to_dispatch_min")
    limits = data.reg("route.overfill_limits")
    rows = []
    for n in NUC:
        th = data.half_life(n, "min")
        t_tr = [model.max_transport_time(th, f, proc[n], wait) for f in limits]
        rad = [model.delivery_radius(t / 60, v) for t in t_tr]
        rows.append((n, th, proc[n], t_tr, rad))
    return v, wait, limits, rows
# [end: solve]


def main():
    v, wait, limits, rows = solve()
    r = Report()
    r.line(f"Road {v:.0f} km/h; wait before injection {wait:.0f} min; "
           "radius in km (0 = impossible)")
    r.line()
    head = ["nuclide", "T1/2 min", "proc min"] + [f"R F={f:g}" for f in limits]
    r.table(head, [[n, th, p] + rad for n, th, p, t, rad in rows],
            ["s", ".4g", ".0f"] + [".0f"] * len(limits))
    r.line()
    four = data.reg("route.road_hours_max")
    r.kv("radius at the 4 h road limit", four * v, ".0f", "km")
    f18 = next(x for x in rows if x[0] == "F-18")
    r.kv("F-18: transport time allowed, F=3", f18[3][1], ".0f", "min")
    r.save("companion/ch05/expected/we1_radius.txt")
    write_csv("diagrams/data/ch05-radius.csv", ["idx"] + [f"f{i}" for i in range(len(limits))],
              [[k + 1] + [v if v > 0 else float("nan") for v in x[4]]
               for k, x in enumerate(rows)])


if __name__ == "__main__":
    main()
