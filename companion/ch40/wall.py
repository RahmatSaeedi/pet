"""The wall between the uptake room and the office: the running case of the
chapter. Nothing is computed twice: the numbers come from Chapter 34 and from
design studio V (Chapter 35); this program only combines them.
Output: expected/wall.txt"""
import math
import common as c
from common import Report

GOAL = 0.1            # mSv/a, teaching design goal of area B (Chapter 34)
D1 = c.handover(34)["uptake_room.D1_annual_at_1m"]["value"]
if D1 > 100:          # stored in microsievert
    D1 /= 1000.0


# [start: wall]
def wall():
    """Dose over goal of the full-time neighbour, sheet by sheet."""
    k = lambda s: c.kv(35, "ds5_barrier", s)          # noqa: E731
    f = {n: k(f"dose over goal behind {n} sheets") for n in (11, 13, 14, 15, 16)}
    body, third = k("body factor at 2.5 m"), 1.5
    return dict(none=D1 / 2.5 ** 2, f=f, body=body, third=third,
                now=f[14] * body, with_third=f[14] * body * third,
                after=f[16] * body * third, B=GOAL / (D1 / 2.5 ** 2),
                measured=c.kv(35, "ds5_dose", "measured over model"))
# [end: wall]


# [start: leaves]
def leaves():
    """The nine leaves of the wall claim, multiplied one by one."""
    lam_t = math.log(2) * 60.0 / 109.77                    # F-18, one uptake hour
    decay = (1 - math.exp(-lam_t)) / lam_t
    one = 0.1345 * 0.64 * 250 * 1.0 * decay * 750          # microsievert a year at 1 m
    near = one / 1000 / 2.5 ** 2
    return dict(decay=decay, one_metre=one, near=near,
                behind=near * wall()["f"][14] * GOAL / (D1 / 2.5 ** 2))
# [end: leaves]


def store(d=40.0, extent=1.2, uptake=6, scan=2):
    """One-line bound for the store room: every room of Chapter 34 at the nearest
    point, no wall, a person there all year. extent = 1.17 far from a patient
    (photon transport), rounded up."""
    scan1 = c.handover(34)["scan_room.D1_annual_at_1m"]["value"]
    scan1 = scan1 / 1000.0 if scan1 > 100 else scan1
    s = uptake * D1 + scan * scan1
    b = s * extent / d ** 2
    return dict(all_rooms=s, bound=b, third=1.5 * b, d_goal=math.sqrt(s * extent / GOAL))


def main():
    w = wall()
    r = Report()
    r.line("the office wall, full-time neighbour, teaching goal 0.1 mSv/a")
    r.kv("dose a year at 1 m (mSv/a)", D1, ".2f")
    r.kv("dose at 2.5 m without a wall", w["none"], ".3f")
    r.kv("transmission the goal asks for", w["B"], ".4f")
    for n, x in w["f"].items():
        r.kv(f"dose over goal, {n} sheets", x, ".3f")
    r.kv("14 sheets with the body factor", w["now"], ".3f")
    r.kv("14 sheets, body, third scanner", w["with_third"], ".3f")
    r.kv("16 sheets, body, third scanner", w["after"], ".3f")
    r.kv("13 sheets with the body factor", w["f"][13] * w["body"], ".3f")
    r.kv("11 sheets with the body factor", w["f"][11] * w["body"], ".3f")
    r.kv("measured rate over model", w["measured"], ".3f")
    r.kv("16 sheets, all that, measured rate", w["after"] * w["measured"], ".3f")
    r.kv("sheets that bring it below 1 again",
         16 + math.ceil(6.5 * math.log(w["after"] * w["measured"]) / 1.6), "d")
    x = w["now"]
    for i in range(1, 4):
        x *= 1.04
        r.kv(f"after {i} changes of 4 percent", x, ".3f")
    r.line("the leaves multiplied by hand (lesson e-claim)")
    lv = leaves()
    r.kv("mean of the decay over the uptake hour", lv["decay"], ".4f")
    r.kv("at 1 m, microsievert a year", lv["one_metre"], ".0f")
    r.kv("at 2.5 m (mSv/a)", lv["near"], ".3f")
    r.kv("behind 14 sheets (mSv/a)", lv["behind"], ".4f")
    r.kv("the same without the decay (mSv/a)", lv["behind"] / lv["decay"], ".4f")
    s = store()
    r.line("the store room at 40 m, all rooms, no wall (lesson e-graded)")
    r.kv("six uptake and two scan rooms at 1 m (mSv/a)", s["all_rooms"], ".1f")
    r.kv("bound at 40 m (mSv/a)", s["bound"], ".4f")
    r.kv("with the third scanner", s["third"], ".4f")
    r.kv("distance at which the bound equals the goal (m)", s["d_goal"], ".1f")
    r.save("companion/ch40/expected/wall.txt")


if __name__ == "__main__":
    main()
