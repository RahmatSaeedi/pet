"""WE 10-2 (A): reflector savings, two-group against one-group.

Slab problem of WE 10-1 (fresh LEU, transverse leakage from the HRR
height). For water and graphite reflectors of growing thickness:
  two-group: delta = a_bare - a_crit from the 4x4 determinant (k = 1);
  one-group (thermal): eq-ch10-delta1 with Dc/Dr = D2c/D2r, L_r = L2r;
  one-group (migration): the same with L_r = M_r = sqrt(L1r^2 + L2r^2).
The one-group buckling is the modified one-group B^2 = (k_inf - 1)/M^2.
Also the thickness at which graphite overtakes water (bisection).
"""
from __future__ import annotations

import math

from scipy.optimize import brentq

from slabcase import mats
from common import data, model
from homayoun.report import Report, write_csv


def one_group(f, r, t, length):
    kinf = model.kinf(f)
    m2 = model.lengths(f)[2]
    b = math.sqrt((kinf - 1) / m2)
    return model.one_group_savings(f.D2, r.D2, length, b, t)


# [start: solve]
def solve():
    f, refl = mats()
    thick = data.reg("ch10.slab_reflector_cm") + [math.inf]
    rows = []
    for name in ("water", "graphite"):
        r = refl[name]
        k1, k2, _ = model.reflector_params(r)
        l2r, mr = 1 / k2, math.sqrt(1 / k1 ** 2 + 1 / k2 ** 2)
        for t in thick:
            d2 = model.slab_savings_two_group(f, r, t)
            rows.append((name, t, d2, one_group(f, r, t, l2r),
                         one_group(f, r, t, mr)))
    w, g = refl["water"], refl["graphite"]
    t_cross = brentq(lambda t: model.slab_savings_two_group(f, g, t)
                     - model.slab_savings_two_group(f, w, t), 5.0, 30.0)
    return rows, t_cross
# [end: solve]


def main():
    rows, t_cross = solve()
    r = Report()
    r.line("Reflector savings (cm), slab of WE 10-1; T = reflector thickness")
    r.table(["reflector", "T cm", "two-group", "1g thermal", "1g migration"],
            [[n, "inf" if math.isinf(t) else f"{t:.1f}", a, b, c]
             for n, t, a, b, c in rows],
            ["s", "s", ".3f", ".3f", ".3f"])
    r.line()
    r.kv("graphite overtakes water at T", t_cross, ".2f", "cm")
    r.save("companion/ch10/expected/we2_savings.txt")
    grid = [x * 0.5 for x in range(2, 81)]
    f, refl = mats()
    out = []
    for t in grid:
        out.append([t] + [model.slab_savings_two_group(f, refl[n], t)
                          for n in ("water", "graphite")]
                   + [one_group(f, refl[n], t, 1 / model.reflector_params(refl[n])[1])
                      for n in ("water", "graphite")])
    write_csv("diagrams/data/ch10-savings.csv",
              ["t", "w2", "g2", "w1", "g1"], out)


if __name__ == "__main__":
    main()
