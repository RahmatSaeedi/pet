"""Lesson sec-ch36-f-redundancy: redundancy, independence and the common
cause. Chapter 5's identical_with_ccf is the check route; the book's own
1oo2 and 2oo3 forms are the model. Output: expected/l_f_redundancy.txt"""
import common as c
from common import Report, m


# [start: solve]
def table():
    a = c.a36("reliability")
    u1 = a["u1_per_demand"]
    m5 = c.ch5()
    rows = []
    for b in [0.0] + list(a["beta_list"]):
        u12 = m.one_oo_two_unavail(u1, b)
        u23 = m.two_oo_three_unavail(u1, b)
        chk = 1.0 - m5.identical_with_ccf(1.0 - u1, 2, b)
        rows.append((b, u12, chk, u23))
    return u1, rows
# [end: solve]


def main():
    u1, rows = table()
    r = Report()
    r.kv("one train, failure on demand", u1, ".1e")
    r.line()
    r.table(["beta", "1oo2", "Ch 5 form", "2oo3", "1oo2 / u1"],
            [[b, a, k, t, a / u1] for b, a, k, t in rows],
            [".2f", ".3e", ".3e", ".3e", ".4f"])
    r.line()
    b = rows[-1][0]
    r.kv("at beta = 0.2, 1oo2 over its independent value",
         rows[-1][1] / rows[0][1], ".1f")
    r.kv("at beta = 0.2, 2oo3 over 1oo2 (base: 1oo2)",
         rows[-1][3] / rows[-1][1], ".3f")
    r.save(c.out("l_f_redundancy"))


if __name__ == "__main__":
    main()
