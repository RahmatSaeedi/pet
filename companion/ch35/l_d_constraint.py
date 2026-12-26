"""Lesson sec-ch35-d-constraint: dividing a limit into constraints and shares.
Output: expected/l_d_constraint.txt"""
import common as c
from common import Report, m, data


# [start: solve]
def shares():
    b = data.reg("ch35.constraint_budget")
    lim = data.reg("icrp103.limits_planned")
    cw = b["worker_constraint_mSv_per_a"]
    rows = [[k, v, v * cw] for k, v in b["shares"].items()]
    return b, lim, cw, rows
# [end: solve]


def main():
    b, lim, cw, rows = shares()
    r = Report()
    L = lim["occupational_effective_mSv_per_a_avg5"]
    r.kv("ICRP 103 occupational average (mSv/a)", L, ".1f")
    r.kv("worker constraint chosen (mSv/a)", cw, ".1f")
    r.kv("constraint / limit", cw / L, ".3f")
    r.kv("limit / constraint", L / cw, ".2f")
    r.line()
    r.table(["source", "share", "goal (mSv/a)"], rows, ["", ".2f", ".2f"])
    r.kv("sum of shares", sum(v for _, v, _ in rows), ".2f")
    r.line()
    pu = lim["public_effective_mSv_per_a"]
    pc = b["public_constraint_mSv_per_a"]
    r.kv("public limit (mSv/a)", pu, ".2f")
    r.kv("public constraint chosen (mSv/a)", pc, ".2f")
    r.kv("public constraint / public limit", pc / pu, ".2f")
    r.line()
    r.line("one person in k independent sources, each at its constraint c")
    r.line("k = 1..6 (workers): total k * c, margin to 20 mSv")
    rows = [[k, k * cw, L - k * cw] for k in range(1, 7)]
    r.table(["k", "total (mSv)", "margin (mSv)"], rows, ["d", ".1f", ".1f"])
    r.save("companion/ch35/expected/l_d_constraint.txt")


if __name__ == "__main__":
    main()
