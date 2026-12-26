"""Chapter 5 lesson: specific activity of carrier-added Lu-177 falls with
time after the end of irradiation, because the stable Lu carrier stays while
Lu-177 decays (eq-ch05-sa-decay). Starting atom fraction: the teaching value
receptor.ca_lu177_atom_fraction; NCA for comparison (fraction 1 at t = 0,
Lu-177 decays to Hf, so no Lu carrier grows in).
"""
from __future__ import annotations

import math

from common import data, model
from homayoun.report import Report, write_csv

DAYS = [0, 1, 2, 3, 5, 7, 10, 14]


# [start: solve]
def solve():
    th = data.half_life("Lu-177", "d")
    lam = math.log(2) / th
    me = data.nuclear()["mass_excess"]["Lu-177"]["value"] / 1000.0
    a_max = model.max_specific_activity(th * 86400, model.molar_mass(177, me))
    th0 = data.reg("receptor.ca_lu177_atom_fraction")
    rows = []
    for t in DAYS:
        f = math.exp(-lam * t)
        theta = th0 * f / (th0 * f + (1 - th0))      # Lu-177 atom fraction
        rows.append((t, theta, a_max * theta / 1e12, a_max / 1e12))
    return th0, rows
# [end: solve]


def main():
    th0, rows = solve()
    r = Report()
    r.line(f"Carrier-added Lu-177, atom fraction {th0:.2f} at the end of "
           "irradiation")
    r.line("a = a_max x theta(t); NCA keeps a_max (decay product is Hf)")
    r.line()
    r.table(["day", "theta", "CA TBq/g", "NCA TBq/g"], [list(x) for x in rows],
            ["d", ".4f", ".1f", ".1f"])
    r.kv("CA specific activity day 7 / day 0", rows[5][2] / rows[0][2], ".3f")
    r.save("companion/ch05/expected/sa_decay.txt")
    write_csv("diagrams/data/ch05-sa-decay.csv", ["day", "ca", "nca"],
              [[x[0], x[2], x[3]] for x in rows])


if __name__ == "__main__":
    main()
