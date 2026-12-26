"""Lesson h: why a water trap peaks the thermal flux. Neutron balance of
the benchmark trap in the equivalent cylinder (per unit of fast neutrons
entering the trap): fast neutrons removed in the trap (slowed down or
absorbed), fast axial leakage, thermal neutrons born in the trap, thermal
absorption and axial leakage in the trap, and the net thermal current
OUT of the trap into the fuel. Also the trap radius of the largest centre
flux against the diffusion lengths of water.
"""
from __future__ import annotations

import math

import numpy as np

from common import bz2, hrr_solve, model, trap_radius_one_position, water
from homayoun.report import Report


# [start: solve]
def solve():
    rt = trap_radius_one_position()
    sol, _ = hrr_solve(rt)
    w = water()
    t = sol.region == 0
    v = sol.vol[t]
    i1 = float(np.sum(sol.phi1[t] * v))
    i2 = float(np.sum(sol.phi2[t] * v))
    b2 = bz2()
    fast_in = (w.Sr1 + w.D1 * b2) * i1          # = net fast current in
    born = w.S12 * i1
    absorbed = w.Sa2 * i2
    axial2 = w.D2 * b2 * i2
    out = born - absorbed - axial2              # net thermal current out
    l1, l2, _ = model.lengths(w)
    return dict(rt=rt, fast_in=fast_in, fast_abs=w.Sa1 * i1 / fast_in,
                fast_ax=w.D1 * b2 * i1 / fast_in, born=born / fast_in,
                absorbed=absorbed / fast_in, axial2=axial2 / fast_in,
                out=out / fast_in, l1=math.sqrt(l1), l2=math.sqrt(l2))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line(f"Benchmark trap (r = {s['rt']:.3f} cm), per fast neutron entering")
    r.kv("absorbed while fast", s["fast_abs"], ".4f")
    r.kv("lost axially while fast", s["fast_ax"], ".4f")
    r.kv("thermalized in the trap", s["born"], ".4f")
    r.kv("  absorbed as thermal in the trap", s["absorbed"], ".4f")
    r.kv("  lost axially as thermal", s["axial2"], ".4f")
    r.kv("  returned to the fuel as thermal", s["out"], ".4f")
    r.line()
    r.kv("water L1 = sqrt(D1/S_R1)", s["l1"], ".2f", "cm")
    r.kv("water L2 = sqrt(D2/Sa2)", s["l2"], ".2f", "cm")
    r.save("companion/ch10/expected/trap_balance.txt")


if __name__ == "__main__":
    main()
