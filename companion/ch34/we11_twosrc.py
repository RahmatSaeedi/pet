"""WE 34-11 (A): one wall seen by two uptake rooms at different distances.
Output: expected/we11_twosrc.txt"""
from __future__ import annotations

import common as c
from common import Report, m
import l_suite as ls


def main():
    d1 = ls.annual_unshielded_mSv(750)
    rep = Report()
    rep.line("WE 34-11: two uptake rooms behind one wall, unequal distances")
    rep.kv("D1 of one room (mSv/a at 1 m)", d1, ".3f")
    rep.line("case                       sum D1/d^2   B       Pb MC mm   TG-108")
    cases = [("near room only (2.5 m)", (2.5,)),
             ("far room only (4.0 m)", (4.0,)),
             ("both: 2.5 m and 4.0 m", (2.5, 4.0)),
             ("both at 2.5 m", (2.5, 2.5))]
    res = {}
    for name, ds in cases:
        s = sum(d1 / d ** 2 for d in ds)           # mSv/a at the point
        b = c.P_B / s
        x = c.mc_x(b, "Pb") * 10 if b < 1 else 0.0
        xa = c.archer_x(b, "Pb") * 10 if b < 1 else 0.0
        res[name] = x
        rep.line(f"{name:26s} {s:9.3f} {b:8.4f} {x:9.2f} {xa:9.2f}")
    rep.line()
    near, far, both = (res[cases[i][0]] for i in (0, 1, 2))
    rep.kv("sum of the two separate walls (wrong), mm", near + far, ".2f")
    rep.kv("true combined wall, mm", both, ".2f")
    rep.kv("extra over the near room alone, mm", both - near, ".2f")
    rep.kv("far room alone would need, mm", far, ".2f")
    rep.save("companion/ch34/expected/we11_twosrc.txt")


if __name__ == "__main__":
    main()
