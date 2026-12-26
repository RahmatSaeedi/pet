"""WE 42-1 (A): exceedance probability over the facility life, and the PGA that goes with it (by hand: a straight line on log paper)."""
from __future__ import annotations

import math

import common as c
import model as m

Report = c.Report


def main():
    r = Report()
    life = c.LIFE["life_y"]
    lam = c.curve("pga", 32, 32)
    P = 0.05
    T = m.return_period_for(P, life)
    p = c.pub_load()
    a1, a2, T1, T2 = p["curve_pga_475"], p["curve_pga_2475"], c.LIFE["tr_a"], c.LIFE["tr_b"]
    s = math.log(a2 / a1) / math.log(T2 / T1)
    a = a1 * (T / T1) ** s
    r.line(f"P = {P} in {life:.0f} a: ln(1-P) = {math.log(1 - P):.5f}, T = {T:.1f} a")
    r.line(f"slope between the points {T1:.0f} a and {T2:.0f} a: ln({a2:.4f}/{a1:.4f})/ln({T2:.0f}/{T1:.0f}) = {s:.4f}, 1/s = {1 / s:.2f}")
    r.line(f"a = {a1:.4f} x ({T:.0f}/{T1:.0f})^{s:.4f} = {a:.4f} g")
    z = m.level_at_rate(c.Z_GRID, lam, 1 / T)
    r.line(f"from the computed curve: {z:.4f} g; the straight line is {100 * (a / z - 1):+.1f} %")
    c.publish(we1=[T, s, a, z])
    r.save(c.out("we1"))


if __name__ == "__main__":
    main()
