"""Lesson sec-ch36-c-objective: risk as frequency times consequence, the
equal-risk line, and why a rare large event is not the same as a frequent
small one. Output: expected/l_c_objective.txt"""
import common as c
from common import Report, m


# [start: solve]
def solve():
    s = c.a36("risk_scenarios")
    rows = []
    for f, d in zip(s["freq_per_a"], s["dose_mSv"]):
        rows.append((f, d, m.risk(f, d)))
    return rows
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("four invented scenarios: frequency f, dose C, risk f x C")
    r.table(["f (1/a)", "C (mSv)", "f x C (mSv/a)"],
            [[f, d, k] for f, d, k in rows], [".0e", ".0e", ".1e"])
    r.line()
    level = rows[1][2]
    r.line(f"equal-risk line through scenario 2: R = {level:.1e} mSv/a")
    r.table(["C (mSv)", "f needed (1/a)"],
            [[d, m.iso_risk_frequency(level, d)] for _, d, _ in rows],
            [".0e", ".1e"])
    r.line()
    r.kv("ratio of the largest to the smallest C", rows[-1][1] / rows[0][1],
         ".0e")
    r.kv("ratio of the smallest to the largest f", rows[-1][0] / rows[0][0],
         ".0e")
    r.save(c.out("l_c_objective"))


if __name__ == "__main__":
    main()
