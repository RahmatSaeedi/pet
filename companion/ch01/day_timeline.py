"""Chapter 1 lesson: a sample FDG day at the campus centre (two scanners).

Injection every slot/scanners minutes (WE 1-2), uptake fdg.uptake_min, scan
slot pet.slot_min on alternating scanners. Prints each patient's injection,
scan start and scan end, and the day's last scan end.
"""
from __future__ import annotations

import inputs
from inputs import data
from homayoun.report import Report
import we2_batches


# [start: solve]
def solve():
    n, dt = we2_batches.patients_per_day()
    t0 = inputs.hhmm(data.reg("pet.first_injection"))
    up = data.reg("fdg.uptake_min")
    slot = data.reg("pet.slot_min")
    k = data.reg("pet.scanners")
    free = [0.0] * k                      # time each scanner becomes free
    rows = []
    for j in range(n):
        inj = t0 + j * dt
        s = j % k
        start = max(inj + up, free[s])
        free[s] = start + slot
        rows.append((j + 1, inj, s + 1, start, start + slot, start - inj))
    return n, dt, up, slot, rows
# [end: solve]


def main():
    n, dt, up, slot, rows = solve()
    r = Report()
    r.line(f"{n} FDG patients; injection every {dt:.1f} min; uptake {up:.0f} min; "
           f"slot {slot:.0f} min")
    r.line()
    tab = [[p, inputs.clock(i), s, inputs.clock(a), inputs.clock(b), w]
           for p, i, s, a, b, w in rows]
    r.table(["patient", "inject", "scanner", "scan start", "scan end",
             "inj->scan min"], tab, ["d", "s", "d", "s", "s", ".0f"])
    r.line()
    r.kv("last scan ends", inputs.clock(max(x[4] for x in rows)))
    r.kv("longest injection-to-scan time", max(x[5] for x in rows), ".0f", "min")
    r.save("companion/ch01/expected/day_timeline.txt")


if __name__ == "__main__":
    main()
