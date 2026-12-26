"""Lesson sec-ch36-f-class: the teaching classification rule applied to ten
generic components. The rule is the book's, not a published method.
Output: expected/l_f_class.txt"""
import common as c
from common import Report, m


# [start: solve]
def classify_all():
    rows = []
    for name, fn, cons, red in c.a36("ssc_list"):
        rows.append((name, fn, cons, red, m.classify(fn, cons, red)))
    return rows
# [end: solve]


def main():
    rows = classify_all()
    r = Report()
    r.table(["component", "safety fn", "failure", "cover", "class"],
            [[n, "yes" if f else "no", k, "yes" if d else "no", cl]
             for n, f, k, d, cl in rows], ["s", "s", "s", "s", "d"])
    r.line()
    for cl in (1, 2, 3, 0):
        r.kv(f"components in class {cl}", sum(1 for x in rows if x[4] == cl),
             "d")
    r.save(c.out("l_f_class"))


if __name__ == "__main__":
    main()
