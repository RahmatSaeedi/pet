"""WE 34-2 (D): lead requirement versus patient throughput.
Output: expected/we2_throughput.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_suite as ls
import we1_uptake as w1


def main():
    rep = Report()
    rep.line("WE 34-2: lead (MC curve, mm) vs patients per room per day")
    rep.line("zone b goal, d = 2.5 m, T = 1; 250 MBq;")
    rep.line("p/room/day  scanners*rooms  D1 mSv/a    B      Pb MC   Pb TG-108")
    for sc, rooms in ((2, 6), (3, 6), (3, 9), (2, 4)):
        pd = sc * 9 / rooms
        d1, b, x = w1.barrier(c.P_B, 2.5, 1.0, scanners=sc) if rooms == 6 else (
            (lambda v: (v, m.b_required(c.P_B, 2.5, 1.0, 1.0, v), None))(
                ls.annual_unshielded_mSv(ls.visits(sc, rooms))))
        if x is None:
            x = (m.narrow_x(b, "Pb") * 10, c.mc_x(b, "Pb") * 10, c.archer_x(b, "Pb") * 10)
        rep.line(f"{pd:9.2f} {sc:7d}*{rooms:<3d} {d1:10.2f} {b:9.4f} {x[1]:8.2f} {x[2]:9.2f}")
    rep.line()
    rep.line("lead added per doubling of the workload (narrow, MC, TG-108), mm")
    for pd in (1.5, 3.0, 4.5):
        row = []
        for f in (pd, 2 * pd):
            d1 = ls.annual_unshielded_mSv(f * 250)
            b = m.b_required(c.P_B, 2.5, 1.0, 1.0, d1)
            row.append((m.narrow_x(b, "Pb") * 10, c.mc_x(b, "Pb") * 10, c.archer_x(b, "Pb") * 10))
        rep.line(f"from {pd:3.1f} to {2 * pd:4.1f}: " + "  ".join(
            f"{row[1][i] - row[0][i]:5.2f}" for i in range(3)))
    rep.kv("ln2/mu_Pb (mm)", math.log(2) / m.mu_lin("Pb") * 10, ".3f")
    rep.line()
    rep.line("activity per patient (A-023) at 3 patients per room per day")
    for name, a in (("FDG 250", 250.0), ("DCFPyL-F18 333", 333.0), ("FDG 370", 370.0)):
        d1 = ls.annual_unshielded_mSv(3.0 * 250, a)
        b = m.b_required(c.P_B, 2.5, 1.0, 1.0, d1)
        rep.line(f"{name:16s} D1 {d1:7.2f} mSv/a  B {b:7.4f}  Pb MC {c.mc_x(b, 'Pb') * 10:6.2f} mm")
    rep.save("companion/ch34/expected/we2_throughput.txt")


if __name__ == "__main__":
    main()
