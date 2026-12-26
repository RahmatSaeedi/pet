"""Chapter 1 lesson: the ENDLESS-DAY limit of the corridor wait.

Kingman's approximation (eq-ch01-kingman) for the mean wait before the
scanner when the day never ends, for walk-in arrivals (c_a^2 = 1) and for
booked arrivals that drift a little (c_a^2 = 0.25), with nearly constant
slots (c_s^2 = 0.1, teaching values). A real day starts empty and closes, so
its mean wait is smaller: queue_day.py simulates it.
"""
from __future__ import annotations

from inputs import data, model
from homayoun.report import Report

RHOS = [0.50, 0.70, 0.80, 0.85, 0.90, 0.95]
_CA_WALK, _CA_BOOK, _CS = data.reg("ch01_teaching.queue_cv2")       # A-019
CASES = [("walk-in", _CA_WALK, _CS), ("booked", _CA_BOOK, _CS)]


# [start: solve]
def solve():
    slot = data.reg("pet.slot_min")
    rows = []
    for rho in RHOS:
        rows.append([rho] + [model.kingman_wait(rho, ca2, cs2, slot)
                             for _, ca2, cs2 in CASES])
    return slot, rows
# [end: solve]


def main():
    slot, rows = solve()
    r = Report()
    r.line(f"Endless day: mean wait before the scanner (min), slot = {slot:.0f} min")
    r.line("c_s^2 = 0.1; walk-in c_a^2 = 1; booked c_a^2 = 0.25")
    r.line()
    r.table(["rho", "walk-in", "booked"], [[x[0], x[1], x[2]] for x in rows],
            [".2f", ".1f", ".1f"])
    r.line()
    r.kv("booked, wait at 0.95 / wait at 0.80", rows[-1][2] / rows[2][2], ".1f")
    r.kv("rho = 0.9, c_a^2 = 0.1 (self-test)",
         model.kingman_wait(0.9, 0.1, _CS, slot), ".1f", "min")
    r.save("companion/ch01/expected/queue.txt")


if __name__ == "__main__":
    main()
