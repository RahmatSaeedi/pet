"""WE 41-4: the N-squared matrix of ten generic campus systems, its feedback blocks, and the
smallest set of interfaces whose removal makes the order of design acyclic (A-810).
Output: expected/we4_n2.txt"""
import itertools
import common as c
from common import Report, m


def main():
    v = c.reg("interfaces")
    names, e = v["systems_en"], [tuple(x) for x in v["edges"]]
    n = len(names)
    r = Report()
    r.line("N-squared matrix: row i gives to column j (X)")
    # [start: solve]
    hdr = "                " + " ".join(f"{k + 1:>2}" for k in range(n))
    r.line(hdr)
    for i in range(n):
        row = " ".join(" X" if (i, j) in e else " ." for j in range(n))
        r.line(f"{i + 1:>2} {names[i]:<13}{row}")
    r.line()
    r.kv("interfaces", len(e), "d")
    r.kv("out-degree, max (system giving the most)",
         max(sum(1 for a, _ in e if a == i) for i in range(n)), "d")
    r.kv("in-degree, max (system receiving the most)",
         max(sum(1 for _, b in e if b == i) for i in range(n)), "d")
    found = None
    for k in range(1, 5):
        for cut in itertools.combinations(e, k):
            rest = [x for x in e if x not in cut]
            if all(len(b) == 1 for b in m.scc(n, rest)):
                found = cut
                break
        if found:
            break
    r.kv("smallest feedback set (interfaces to cut)", len(found), "d")
    for a, b in found:
        r.line(f"  {names[a]} -> {names[b]}")
    # [end: solve]
    r.save("companion/ch41/expected/we4_n2.txt")
    return found


if __name__ == "__main__":
    main()
