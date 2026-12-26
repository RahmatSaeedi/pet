"""WE 36-2 (G): classification of ten generic components, and how fragile
each class is: change ONE attribute and count the components whose class
moves. Output: expected/we2_class.txt"""
import common as c
from common import Report, m

LEV = ["none", "low", "medium", "high"]


# [start: solve]
def flips():
    rows = []
    for name, fn, cons, red in c.a36("ssc_list"):
        base = m.classify(fn, cons, red)
        ch = []
        ch.append(m.classify(not fn, cons, red))
        i = LEV.index(cons)
        for j in (i - 1, i + 1):
            if 0 <= j < 4:
                ch.append(m.classify(fn, LEV[j], red))
        ch.append(m.classify(fn, cons, not red))
        moved = sum(1 for x in ch if x != base)
        rows.append((name, base, moved, len(ch)))
    return rows
# [end: solve]


def main():
    rows = flips()
    r = Report()
    r.table(["component", "class", "flips that move it", "flips tried"],
            [[a, b, d, e] for a, b, d, e in rows], ["s", "d", "d", "d"])
    r.line()
    r.kv("components moved by at least one flip",
         sum(1 for x in rows if x[2] > 0), "d", f"of {len(rows)}")
    r.kv("share of all flips that move a class",
         100 * sum(x[2] for x in rows) / sum(x[3] for x in rows), ".1f", "%")
    r.save(c.out("we2_class"))


if __name__ == "__main__":
    main()
