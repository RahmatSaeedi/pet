"""Lesson f-suite and c-goal: workload, share that may pass, thickness.
Output: expected/l_suite.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


# [start: annual]
def annual_unshielded_mSv(visits_per_year, a0=None, uptake_min=None):
    """Unshielded dose a year at 1 m from the uptake patients of one room."""
    a0 = c.A_FDG if a0 is None else a0
    t = c.UP["uptake_min"] if uptake_min is None else uptake_min
    per_visit = c.GAMMA * a0 * c.FB * m.time_avg_factor(t) * t / 60.0   # uSv at 1 m
    return per_visit * visits_per_year / 1000.0
# [end: annual]


def visits(scanners, rooms=None):
    up = c.UP
    rooms = up["rooms"] if rooms is None else rooms
    return scanners * up["patients_per_scanner_day"] / rooms * up["days_per_year"]


def scan_d1():
    """Unshielded dose a year at 1 m of one scan room (mSv)."""
    up = c.UP
    t0 = up["uptake_min"] + up["setup_min"]
    per = c.GAMMA * c.A_FDG * c.FB * (m.decay_factor(t0) - m.decay_factor(t0 + up["scan_min"])) / m.lam_per_min() / 60.0
    return per * up["patients_per_scanner_day"] * up["days_per_year"] / 1000.0


def thickness_row(bt):
    """mm lead and cm concrete: narrow, MC curve, TG-108 curve."""
    if bt >= 1.0:
        return (0.0,) * 6
    return (m.narrow_x(bt, "Pb") * 10, c.mc_x(bt, "Pb") * 10, c.archer_x(bt, "Pb") * 10,
            m.narrow_x(bt, "concrete"), c.mc_x(bt, "concrete"), c.archer_x(bt, "concrete"))


def main():
    rep = Report()
    d1 = annual_unshielded_mSv(visits(2))
    rep.kv("visits per room a year", visits(2), ".0f")
    rep.kv("dose per visit at 1 m (uSv)", d1 / visits(2) * 1000, ".2f")
    rep.kv("D1 (mSv/a)", d1, ".3f")
    rep.kv("no wall, 2.5 m (mSv/a)", d1 / 6.25, ".3f")
    rep.line("  P    d     T        B       Pb mm narrow  MC  TG-108 | concrete cm")
    for p, d, t in ((c.P_B, 2.5, 1.0), (c.P_B / 2, 2.5, 1.0), (c.P_B / 10, 2.5, 1.0), (c.P_A, 2.5, 1.0), (c.P_B, 2.5, 0.2),
                    (c.P_B, 2.5, 0.05), (c.P_B, 4.0, 1.0), (c.P_B, 5.0, 1.0)):
        b = m.b_required(p, d, t, 1.0, d1)
        r = thickness_row(b)
        rep.line(f"{p:5.2f} {d:4.1f} {t:5.2f} {b:9.5f}  " + " ".join(f"{v:7.2f}" for v in r))
    rep.kv("ln2 / mu, lead narrow (mm)", math.log(2) / m.mu_lin("Pb") * 10, ".2f")
    b = m.b_required(c.P_B, 2.5, 1, 1, d1)
    rep.kv("the 0.05-occupancy wall with someone always there: dose (mSv/a)",
           c.b_of(c.mc_x(b / 0.05, "Pb")) * d1 / 6.25, ".2f")
    rep.line()
    rep.line("your turn (lesson e-curve): 500 patients, 300 MBq, 60 min, 3 m, T 0.5")
    dy = annual_unshielded_mSv(500, 300.0)
    by = m.b_required(c.P_B, 3.0, 0.5, 1.0, dy)
    ry = thickness_row(by)
    rep.kv("D1 / dose with no wall at 3 m, T = 1 (mSv/a)", f"{dy:.2f} / {dy / 9:.3f}")
    rep.kv("B", by, ".4f")
    rep.kv("lead narrow / chapter curve / TG-108 (mm)", f"{ry[0]:.1f} / {ry[1]:.1f} / {ry[2]:.1f}")
    rep.save("companion/ch34/expected/l_suite.txt")


if __name__ == "__main__":
    main()
