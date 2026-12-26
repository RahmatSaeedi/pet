"""Lesson sec-ch43-c-campus: the same method on four published source terms.
Wall thickness at which the wall FACE (r = 1.5 m of A-846 for room sources) is
itself the boundary. Output: expected/l_c4_campus.txt"""
import math
import common as c
from common import Report, m


def thickness_for(d1, r_m, limit, T=1.0):
    """Smallest concrete thickness (cm) with D1 B(t) T / r^2 <= limit."""
    if d1 * T / r_m ** 2 <= limit:
        return 0.0
    lo, hi = 0.0, 45.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if c.m.dose_at(r_m, mid, d1, T) > limit:
            lo = mid
        else:
            hi = mid
    return hi


def main():
    d = c.m.reg("rad_designation")
    w = c.m.reg("wall_options")
    srcs = [("uptake room", c.m.published(34, "uptake_room.D1_annual_at_1m")),
            ("scan room", c.m.published(34, "scan_room.D1_annual_at_1m")),
            ("waste store (1.5 m)", c.m.published(34, "waste_store.annual_no_wall") * 1.5 ** 2)]
    r = Report()
    r.kv("wall face distance (A-846)", w["source_to_wall_face_m"], ".1f", "m")
    r.line()
    # [start: solve]
    rf = w["source_to_wall_face_m"]
    rows = []
    for name, d1 in srcs:
        ts = [thickness_for(d1, rf, lim) for lim in (
            d["controlled_mSv_per_a"], d["supervised_mSv_per_a"],
            d["public_constraint_mSv_per_a"])]
        cells = [(">=45" if t > 44.9 else format(t, ".1f")) for t in ts]
        rows.append([name, d1] + cells)
    # [end: solve]
    r.table(["source", "D1 mSv/a", "t_ctrl cm", "t_sup cm", "t_pub cm"], rows,
            ["", ".2f", "", "", ""])
    r.line("(t: concrete needed so the dose at the wall face is at the trigger)")
    r.line()
    for name, d1 in srcs[:1]:
        r.kv("bare dose at the wall face, " + name, d1 / rf ** 2, ".3f", "mSv/a")
    ratio = srcs[2][1] / srcs[0][1]
    r.kv("waste store D1 / uptake room D1", ratio, ".2f")
    r.save(c.OUT + "l_c4_campus.txt")


if __name__ == "__main__":
    main()
