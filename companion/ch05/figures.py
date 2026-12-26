"""Data of the Chapter 5 figures that no other program writes (v5).

calendar   one simulated year of one supplier (250 working days)
mass       mass of 1 GBq of each product, no carrier
beads      12 active atoms alone, and the same 12 among 48 stable ones
aging      activity and specific activity of two Lu-177 vials, relative
floor      days lost a year for 1...5 identical suppliers, three betas
pv         twenty yearly payments and their present values
pvfactor   value today of 1 paid in year t, at 2, 4 and 8 per cent
totals     weighted contribution of each criterion to the three totals
committees histogram of V_B - V_C over 20 000 sets of weights
downday    the three clocks of the down day
market     Mo-99 reactors, largest first
"""
from __future__ import annotations

import math

import numpy as np

from common import data, load, model, mass_number
from homayoun.report import write_csv
import we3_mcda

lessons = load(5, "lessons")      # chapters 1, 4, 8 ... have a lessons.py too

D = "diagrams/data/ch05-"


# [start: calendar]
def calendar(p: float = 0.95, days: int = 250, seed: int = 7):
    """1 = the supplier delivered. One simulated year, drawn once."""
    rng = np.random.default_rng(seed)
    return (rng.random(days) < p).astype(int)
# [end: calendar]


def main():
    ok = calendar()
    write_csv(D + "calendar.csv", ["col", "row", "ok"],
              [[k // 10, k % 10, int(v)] for k, v in enumerate(ok)], spec="d")
    print("calendar: days lost in the simulated year:", int((1 - ok).sum()))

    rows = []
    for k, n in enumerate(["C-11", "F-18", "Ga-68", "Tc-99m", "Cu-64", "Zr-89",
                           "I-131", "Lu-177"]):
        me = data.nuclear()["mass_excess"][n]["value"] / 1000.0
        a = model.max_specific_activity(data.half_life(n, "s"),
                                        model.molar_mass(mass_number(n), me))
        rows.append([k, 1e9 / a * 1e9])                        # ng per GBq
        print(f"mass of 1 GBq {n}: {1e9 / a * 1e9:.4g} ng")
    write_csv(D + "mass.csv", ["idx", "ng"], rows)

    rng = np.random.default_rng(5)
    cells = [(i, j) for i in range(10) for j in range(6)]
    active = {cells[k] for k in rng.choice(60, 12, replace=False)}      # 1 in 5
    write_csv(D + "beads.csv", ["x", "y", "active"],
              [[i + 0.5 + rng.uniform(-0.2, 0.2), j + 0.5 + rng.uniform(-0.2, 0.2),
                int((i, j) in active)] for i, j in cells])

    th, th0 = data.half_life("Lu-177", "d"), data.reg("receptor.ca_lu177_atom_fraction")
    rows = []
    for t in np.linspace(0, 14, 57):
        rows.append([t, 0.5 ** (t / th), model.theta_after_eob(th0, t, th) / th0, 1.0])
    write_csv(D + "aging.csv", ["day", "act", "ca", "nca"], rows)

    p = data.reg("reliability.daily_availability")["regional_supplier"]
    wd = data.reg("campus.work_days")
    betas = (0.0, data.reg("reliability.diverse_beta"), data.reg("reliability.common_cause_beta"))
    rows = [[n] + [(1 - model.identical_with_ccf(p, n, b)) * wd if n > 1 else (1 - p) * wd
                   for b in betas] for n in range(1, 6)]
    write_csv(D + "floor.csv", ["n", "b0", "b2", "b10"], rows)
    for x in rows:
        print("floor", *(f"{v:.4g}" for v in x))

    r = data.reg("costs.discount_rate")
    pay = data.reg("costs.capex_M")["B"] * model.crf(r, data.reg("costs.lifetime_a")["B"])
    rows = [[t, pay, model.present_value(pay, r, t)] for t in range(1, 21)]
    write_csv(D + "pv.csv", ["year", "pay", "pv"], rows)
    print(f"pv: payment {pay:.4f}, first {rows[0][2]:.3f}, last {rows[-1][2]:.3f}, sum {sum(x[2] for x in rows):.4f}")

    write_csv(D + "pvfactor.csv", ["year", "r2", "r4", "r8"],
              [[t] + [model.present_value(1, x, t) for x in (0.02, 0.04, 0.08)]
               for t in range(0, 41)])
    for x in (0.02, 0.04, 0.08):
        print(f"half-life of future money at {x}: {math.log(2) / math.log(1 + x):.2f} a")

    s, w, total, *_ = we3_mcda.solve()
    write_csv(D + "totals.csv", ["opt"] + [f"c{j + 1}" for j in range(7)] + ["sum"],
              [[k, *(w * s[k]), total[k]] for k in range(3)])
    for k in range(3):
        print("totals", "ABC"[k], np.round(w * s[k], 2), round(float(total[k]), 2))

    rng = np.random.default_rng(1)
    ww = rng.dirichlet(w * 50.0, 20000)
    diff = ww @ (s[1] - s[2])
    h, e = np.histogram(diff, bins=np.arange(-2.0, 2.401, 0.1))
    write_csv(D + "committees.csv", ["x", "pct"],
              [[(a + b) / 2, 100 * v / 20000] for a, b, v in zip(e[:-1], e[1:], h)])
    print(f"committees: B first {np.mean(diff > 0):.4f}; median {np.median(diff):.3f}; "
          f"min {diff.min():.2f}; max {diff.max():.2f}")

    *_, cases = lessons.down_day()
    write_csv(D + "downday.csv", ["idx", "arrive", "first"],
              [[k, a / 60, f / 60] for k, (a, f, _) in enumerate(cases.values())])

    cap = sorted(data.reg("supply_market.mo99_reactor_capacity").values(), reverse=True)
    write_csv(D + "market.csv", ["idx", "cap"], [[k, c] for k, c in enumerate(cap)], spec="d")


if __name__ == "__main__":
    main()
