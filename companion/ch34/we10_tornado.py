"""WE 34-10 (E): which input moves the lead thickness most (one at a time,
+-20 %). Output: expected/we10_tornado.txt"""
from __future__ import annotations

import common as c
from common import Report, m
import l_suite as ls


def thickness_mm(p=None, d=2.5, t=1.0, fb=None, a0=None, visits=750.0, tu=60.0):
    p = c.P_B if p is None else p
    a0 = c.A_FDG if a0 is None else a0
    d1 = ls.annual_unshielded_mSv(visits, a0=a0, uptake_min=tu)
    d1 *= (1.0 if fb is None else fb / c.FB)
    b = m.b_required(p, d, t, 1.0, d1)
    return 0.0 if b >= 1 else c.mc_x(b, "Pb") * 10.0


def rows(frac=0.2):
    base = thickness_mm()
    kw = {"P (goal)": "p", "d (distance)": "d", "T (occupancy)": "t",
          "f_b (body)": "fb", "A0 (activity)": "a0", "visits per year": "visits",
          "t_u (uptake time)": "tu"}
    defaults = {"p": c.P_B, "d": 2.5, "t": 1.0, "fb": c.FB, "a0": c.A_FDG,
                "visits": 750.0, "tu": 60.0}
    out = []
    for name, k in kw.items():
        lo, hi = defaults[k] * (1 - frac), defaults[k] * (1 + frac)
        if k == "t":
            hi = 1.0          # occupancy cannot exceed 1: one-sided
        out.append((name, thickness_mm(**{k: lo}), thickness_mm(**{k: hi})))
    return base, out


def main():
    base, out = rows()
    rep = Report()
    rep.line("WE 34-10: Pb (slab MC) mm for B at P_B, d 2.5 m, one uptake room")
    rep.kv("base thickness (mm)", base, ".2f")
    rep.line("input (-20 % / +20 %)     mm at -20   mm at +20   swing (mm)")
    for name, lo, hi in sorted(out, key=lambda r: -abs(r[2] - r[1])):
        rep.line(f"{name:22s} {lo:10.2f} {hi:11.2f} {abs(hi - lo):11.2f}")
    rep.line()
    rep.line("a dose-like input changes B by x1.25 / x0.8: exp-law shift")
    rep.kv("ln(1.25)/mu_Pb (mm), narrow beam", __import__("math").log(1.25) / m.mu_lin("Pb") * 10, ".2f")
    rep.save("companion/ch34/expected/we10_tornado.txt")


if __name__ == "__main__":
    main()
