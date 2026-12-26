"""Lessons e1, e2 and e3: a flat of four rooms in a row, 4 m from door to door.
All 24 orders, and where a chain of best swaps ends. Teaching numbers, typed in
the lesson. Output: expected/l_flat.txt"""
import itertools

import common as c
from common import Report

TRIPS = {("K", "D"): 12, ("B", "T"): 6, ("D", "B"): 3, ("K", "T"): 2}
STEP = 4.0


def walk(o):
    return STEP * sum(n * abs(o.index(a) - o.index(b)) for (a, b), n in TRIPS.items())


def best_swap(o):
    return min(("".join({a: b, b: a}.get(x, x) for x in o) for a, b in itertools.combinations("KDBT", 2)), key=walk)


def main():
    r = Report()
    r.line("K kitchen, D dining, B bedroom, T bathroom; m a day")
    allo = ["".join(p) for p in itertools.permutations("KDBT")]
    half = sorted({min(o, o[::-1]) for o in allo}, key=lambda o: (walk(o), o))
    r.table(["order", "walk"], [[o, walk(o)] for o in half], ["", ".0f"])
    r.kv("orders / mirror pairs", f"{len(allo)} / {len(half)}")
    most = 0
    ends = set()
    for o in allo:
        k = 0
        while walk(best_swap(o)) < walk(o):
            o, k = best_swap(o), k + 1
        most = max(most, k)
        ends.add(walk(o))
    r.kv("chains of best swaps end at", "  ".join(f"{x:.0f}" for x in sorted(ends)))
    r.kv("longest chain, swaps", most, "d")
    o = "KTBD"
    r.line("from KTBD: " + o + f" {walk(o):.0f}  ->  {best_swap(o)} {walk(best_swap(o)):.0f}")
    for a, b in itertools.combinations("KDBT", 2):
        q = "".join({a: b, b: a}.get(x, x) for x in o)
        r.line(f"   swap {a}{b}: {q} {walk(q):.0f}")
    r.save(c.OUT + "l_flat.txt")


if __name__ == "__main__":
    main()
