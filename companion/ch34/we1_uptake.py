"""WE 34-1 (D): barrier (method structure of the common guidance; TG-108 text unread) calculation for an uptake room.
Output: expected/we1_uptake.txt"""
from __future__ import annotations

import common as c
from common import Report, m
import l_suite as ls


# [start: solve]
def barrier(p_goal, d_m, t_occ, scanners=2, fb=None, a0=None):
    """Required transmission and thickness (mm Pb) for one uptake room."""
    fb = c.FB if fb is None else fb
    d1 = ls.annual_unshielded_mSv(ls.visits(scanners), a0) * fb / c.FB
    b = m.b_required(p_goal, d_m, t_occ, 1.0, d1)
    if b >= 1.0:
        return d1, b, (0.0, 0.0, 0.0)
    return d1, b, (m.narrow_x(b, "Pb") * 10, c.mc_x(b, "Pb") * 10,
                   c.archer_x(b, "Pb") * 10)
# [end: solve]


def main():
    rep = Report()
    up = c.UP
    rep.line("WE 34-1: uptake room, F-18, 250 MBq, 60 min uptake")
    rep.kv("Gamma (uGy m2 / MBq h)", c.GAMMA, ".4f")
    rep.kv("body factor f_b", c.FB, ".2f")
    rep.kv("R_t (60 min)", m.time_avg_factor(60), ".4f")
    rep.kv("dose per visit at 1 m (uSv)", c.GAMMA * 250 * c.FB * m.time_avg_factor(60), ".3f")
    rep.kv("visits per room per year", ls.visits(2), ".0f")
    d1, b, x = barrier(c.P_B, c.GEO["d_wall_m"], 1.0)
    rep.kv("D1: unshielded dose a year at 1 m (mSv)", d1, ".3f")
    rep.kv("goal P (mSv/a), fictional zone b", c.P_B, ".2f")
    rep.kv("distance d (m), occupancy T, use U", f"{c.GEO['d_wall_m']}, 1, 1")
    rep.kv("required transmission B", b, ".5f")
    rep.kv("unshielded dose at 2.5 m (mSv/a)", d1 / 2.5 ** 2, ".4f")
    rep.line("lead thickness (mm): narrow / slab MC / TG-108")
    rep.line(f"  {x[0]:.2f} / {x[1]:.2f} / {x[2]:.2f}")
    rep.line()
    rep.line("other goals and distances (lead mm, slab MC)")
    rep.line("goal   d(m)   B        narrow    MC    TG-108")
    for p, d in ((c.P_A, 2.5), (c.P_B, 2.5), (c.P_B, 3.5), (c.P_B, 5.0), (0.3, 2.5)):
        d1x, bx, xx = barrier(p, d, 1.0)
        rep.line(f"{p:4.2f} {d:6.1f} {bx:9.4f} {xx[0]:8.2f} {xx[1]:7.2f} {xx[2]:7.2f}")
    rep.line()
    rep.line("body factor sensitivity (goal b, 2.5 m)")
    for fb in (0.5, 0.64, 1.0):
        d1x, bx, xx = barrier(c.P_B, 2.5, 1.0, fb=fb)
        rep.line(f"f_b {fb:4.2f}: B {bx:8.5f}, lead MC {xx[1]:6.2f} mm")
    rep.line()
    rep.line("check by direct sum of the 60 one-minute steps (not the closed form)")
    lam = m.lam_per_min()
    import math
    s = sum(math.exp(-lam * (k + 0.5)) for k in range(60)) / 60.0
    rep.kv("R_t by midpoint sum", s, ".5f")
    rep.kv("R_t closed form", m.time_avg_factor(60), ".5f")
    rep.save("companion/ch34/expected/we1_uptake.txt")


if __name__ == "__main__":
    main()
