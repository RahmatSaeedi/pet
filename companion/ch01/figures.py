"""Plot data of the Chapter 1 figures that no lesson program writes yet.

Every number comes from the lesson programs or the register, so a figure can
never disagree with the text. Outputs: diagrams/data/ch01-*.csv
"""
from __future__ import annotations

import math

import inputs
from inputs import data, T_HALF_F18 as TH
from homayoun.report import Report, write_csv

LAM = math.log(2) / TH


def day():
    """The FDG day of the pathway lesson: one row per patient (hours)."""
    import day_timeline
    n, dt, up, slot, rows = day_timeline.solve()
    write_csv("diagrams/data/ch01-day.csv",
              ["p", "inj", "start", "end", "scanner"],
              [[p, i / 60, a / 60, b / 60, s] for p, i, s, a, b, w in rows])


def label():
    """The label lesson: 300 MBq at 09:00, injected at 09:30, residual read at
    09:36. Minutes after 09:00, activity in MBq."""
    write_csv("diagrams/data/ch01-label.csv", ["t", "a"],
              [[t, 300 * math.exp(-LAM * t)] for t in range(0, 31)])


def menu():
    """Photon pairs a tracer offers per MBq injected, at its imaging time."""
    import lessons
    rows = []
    for name, tu, unit, use in lessons.MENU:
        f = math.exp(-LAM * tu) if name == "F-18" else \
            math.exp(-math.log(2) * tu / data.half_life(name, unit))
        b = data.nuclear()["nuclides"][name]["beta_plus"]["intensity"] / 100
        rows.append([b, f, b * f])
    write_csv("diagrams/data/ch01-menu.csv", ["b", "f", "r"], rows)


def classes():
    """t10 (hours) of the tracer nuclides, the reactor products and the two
    generator parents, for the supply-class axis (log10 of the hours)."""
    rows = []
    for k, name in enumerate(["Rb-82", "O-15", "N-13", "C-11", "Ga-68", "F-18",
                              "Cu-64", "Mo-99", "Zr-89", "I-124", "Lu-177",
                              "I-131", "Sr-82", "Ge-68"]):
        rows.append([k, math.log10(data.half_life(name, "h") * math.log2(10))])
    write_csv("diagrams/data/ch01-classes.csv", ["k", "lg"], rows)


def minutes():
    """The hospital-B chain in one currency: real minutes of every stage, and
    every loss as the minutes of decay that would cost the same,
    -ln(eta)/lambda (sec-ch01-e-sens)."""
    import we3_eob
    r = Report()
    r.line("Hospital B chain in minutes: a loss eta is worth -ln(eta)/lambda")
    r.line()
    tab, real, ghost = [], 0.0, 0.0
    for st in we3_eob.stages():
        g = -math.log(st.yield_) / LAM
        tab.append([st.name, st.duration, st.yield_, g])
        real += st.duration
        ghost += g
    r.table(["stage", "real min", "eta", "loss as min"], tab, ["s", ".0f", ".4f", ".1f"])
    r.line()
    r.kv("real minutes", real, ".0f", "min")
    r.kv("losses as minutes", ghost, ".1f", "min")
    r.kv("A_EOB / A_inj = exp(lambda sum)", math.exp(LAM * (real + ghost)), ".2f")
    y = data.reg("fdg.synthesis_yield_ndc")
    g = math.log((y + 0.03) / y) / LAM
    r.kv("yield 0.60 -> 0.63 as minutes", g, ".2f", "min")
    r.kv("10 min less", 100 * (math.exp(-LAM * 10) - 1), ".2f", "%")
    r.kv("yield 0.60 -> 0.63", 100 * (math.exp(-LAM * g) - 1), ".2f", "%")
    r.kv("both", 100 * (math.exp(-LAM * (10 + g)) - 1), ".2f", "%")
    r.save("companion/ch01/expected/lesson_minutes.txt")


def two_yields():
    """One synthesis, two yields: 100 units enter at t = 0; the upper curve is
    pure decay, the lower one is the product (sec-ch01-f-yield)."""
    ts = data.reg("fdg.synthesis_min")
    dc = inputs.model.to_decay_corrected(data.reg("fdg.synthesis_yield_ndc"), ts, TH)
    write_csv("diagrams/data/ch01-yields.csv", ["t", "all", "product"],
              [[t, 100 * math.exp(-LAM * t), 100 * dc * math.exp(-LAM * t)]
               for t in range(0, int(ts) + 1)])


def needs():
    """Yearly need of each indication, largest first (sec-ch01-h-epi)."""
    rows = inputs.model.epi_scans(data.reg("campus.catchment_population"),
                                  inputs.indications())
    rows = sorted(rows, key=lambda kv: kv[1])
    write_csv("diagrams/data/ch01-needs.csv", ["k", "n"],
              [[k, v] for k, (name, v) in enumerate(rows)])
    return rows


def worlds(m: int = 14):
    """The first m sampled worlds of WE 1-5 (seed 1), one column each."""
    import we5_mc
    _, n = we5_mc.simulate(we5_mc.SEED1)
    write_csv("diagrams/data/ch01-worlds.csv",
              ["year"] + [f"w{j}" for j in range(m)],
              [[int(y) + 1] + [float(n[y, j]) for j in range(m)]
               for y in we5_mc.YEARS])


def occupancy():
    """Uptake rooms of the two-scanner day: one row per patient (hours after
    the first injection) and the step curve n(t) (sec-ch01-i-little)."""
    n = 18
    gap = data.reg("pet.slot_min") / data.reg("pet.scanners") / 60
    w = data.reg("fdg.uptake_min") / 60
    write_csv("diagrams/data/ch01-stays.csv", ["p", "a", "b"],
              [[k + 1, k * gap, k * gap + w] for k in range(n)])
    ev = sorted([(k * gap, 1) for k in range(n)] + [(k * gap + w, -1) for k in range(n)])
    rows, c = [[0.0, 0]], 0
    for t, d in ev:
        rows.append([t, c])
        c += d
        rows.append([t, c])
    write_csv("diagrams/data/ch01-occupancy.csv", ["t", "n"], rows)
    area = n * w
    busy = (n - 1) * gap
    return area, area / 8, n / (busy + gap)


def poisson():
    """Daily referrals of year 6: Poisson with the mean of daily_peak.txt."""
    import we5_mc
    import numpy as np
    _, d = we5_mc.simulate(we5_mc.SEED1)
    mu = float(np.percentile(d[5], 50)) / data.reg("campus.work_days")
    rows, p = [], math.exp(-mu)
    for k in range(0, 37):
        if k:
            p *= mu / k
        rows.append([k, 100 * p if k <= 18 else 0.0, 100 * p if k > 18 else 0.0])
    write_csv("diagrams/data/ch01-poisson.csv", ["k", "ok", "over"], rows)
    return mu, sum(r[2] for r in rows)


if __name__ == "__main__":
    occupancy()
    poisson()
    needs()
    worlds()
    two_yields()
    minutes()
    day()
    label()
    menu()
    classes()
