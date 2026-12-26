"""The opening puzzle in numbers: where the Lu-177 atoms of the 10 mg, 60 %
target go in each of the three weeks. The weekly balance
    made - decayed - burnt = change
is integrated from the two-step model and printed in the unit of the lesson:
atoms x lambda, in TBq. Output: expected/l_c_puzzle.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data
from l_c_coupled import lu_pair


# [start: solve]
def integral_n(p, b, a, t):
    """Integral of N(t)/n0 from 0 to t for the two-step solution."""
    ib = (1.0 - math.exp(-b * t)) / b
    ia = (1.0 - math.exp(-a * t)) / a
    return p / (a - b) * (ib - ia)


def weekly():
    """One dict per week, everything in TBq (atoms x lambda)."""
    sc, p, b, a = lu_pair()
    n0 = c.lu_atoms(sc)["n176"]
    lam, brn = sc["lam177"], sc["burn"]
    u = lam * n0 / 1e12
    W = 7 * c.DAY
    out = []
    for k in range(3):
        t0, t1 = k * W, (k + 1) * W
        made = p * (math.exp(-b * t0) - math.exp(-b * t1)) / b
        area = integral_n(p, b, a, t1) - integral_n(p, b, a, t0)
        end = float(m.two_step(1.0, p, b, a, t1))
        beg = float(m.two_step(1.0, p, b, a, t0)) if k else 0.0
        out.append(dict(week=k + 1, made=u * made, decayed=u * lam * area,
                        burnt=u * brn * area, change=u * (end - beg),
                        eob=u * end))
    return out


def rates_at(T_d):
    """Production and total loss at day T, TBq per day (atoms x lambda)."""
    sc, p, b, a = lu_pair()
    u = sc["lam177"] * c.lu_atoms(sc)["n176"] / 1e12 * c.DAY
    t = T_d * c.DAY
    return u * p * math.exp(-b * t), u * a * float(m.two_step(1.0, p, b, a, t))
# [end: solve]


def main():
    r = Report()
    r.line("Opening puzzle: 10 mg Lu (60 % Lu-176) in the trap, week by week")
    r.table(["week", "made", "decayed", "burnt", "change", "EOB"],
            [[w["week"], w["made"], w["decayed"], w["burnt"], w["change"],
              w["eob"]] for w in weekly()],
            [".0f", ".2f", ".2f", ".2f", "+.2f", ".2f"])
    r.line("unit: TBq = atoms of Lu-177 x lambda")
    sc, p, b, a = lu_pair()
    u = sc["lam177"] * c.lu_atoms(sc)["n176"] / 1e12
    r.kv("made per week if the target stayed constant", u * p * 7 * c.DAY, ".2f",
         "TBq")
    dv = data.reg("ch25.delivery")
    keep = math.exp(-sc["lam177"] * (dv["cool_h"] + dv["ship_h"]) * c.HOUR)
    r.kv("fraction kept over 60 h", keep, ".3f")
    r.kv("delivery after 14 d and 21 d",
         " ".join(f"{w['eob'] * keep:.2f}" for w in weekly()[1:]), "s", "TBq")
    r.line()
    r.table(["day", "production TBq/d", "loss TBq/d"],
            [[d, *rates_at(d)] for d in (0.0, 7.0, 12.48, 14.0, 21.0)],
            [".2f", ".2f", ".2f"])
    r.save("companion/ch25/expected/l_c_puzzle.txt")


if __name__ == "__main__":
    main()
