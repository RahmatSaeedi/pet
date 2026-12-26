"""WE 27-8: long-lived activity that comes with one week of the world's Mo-99."""
from __future__ import annotations

import common as c
from homayoun.report import Report
from l_sixday import cost
from l_waste import NUCS, WAITS, activity, crossing, peak

LONG = ("Cs-137", "Sr-90")


# [start: solve]
def solve(t_d: float = 5.0, delay_h: float | None = None):
    """Ci at EOB per weekly batch, then after a waiting time (free decay)."""
    delay_h = c.DELAY_H if delay_h is None else delay_h
    a_mo = cost(c.DEMAND_WEEK, t_d, delay_h)[1]                 # Ci at EOB
    f = a_mo / activity("Mo-99", t_d)                           # Ci per (Bq per fission/s)
    later = {d: {n: f * activity(n, t_d, d) for n in NUCS} for d in WAITS}
    return a_mo, later[0.0], later
# [end: solve]


def main():
    a_mo, a0, later = solve()
    r = Report()
    r.line("WE 27-8: one week of world production, 5 d irradiation, 12 h to EOP")
    r.kv("Mo-99 at EOB", a_mo, ".0f", "Ci")
    r.table(["nuclide", "EOB Ci", "30 d", "1 a", "5 a", "10 a"],
            [[n, *[later[d][n] for d in later]] for n in a0],
            ["s", ".5g", ".4g", ".4g", ".4g", ".4g"])
    day, a_pk = peak("Pm-147", 5.0)
    r.kv("Pm-147: largest value", a_pk * a_mo / activity("Mo-99", 5.0), ".1f", "Ci")
    r.kv("   reached after", day, ".0f", "d")
    r.kv("Cs-137 + Sr-90 pass Ce-144 + Pm-147 after", crossing(5.0), ".2f", "a")
    r.kv("sum of the nine products at EOB", sum(a0.values()), ".0f", "Ci")
    s = sum(a0[n] for n in LONG)
    r.kv("Cs-137 + Sr-90, one week", s, ".2f", "Ci")
    r.kv("same in becquerel", s * c.CI, ".3e", "Bq")
    r.kv("same, 52 weeks", s * 52 / 1000.0, ".2f", "kCi")
    a7, b7, _ = solve(7.0)
    r.kv("7 d irradiation: Cs-137 + Sr-90, one week", sum(b7[n] for n in LONG), ".2f", "Ci")
    r.save("companion/ch27/expected/we8_waste.txt")


if __name__ == "__main__":
    main()
