"""Lesson sec-ch41-e-req: allocating a mission availability down a chain, and the
decomposition arithmetic (children cover parents; each child has a parent) (A-807).
Output: expected/l_e_req.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("allocation")
    a, w, names = v["mission_availability"], v["complexity_weights"], v["subsystems_fa"]
    r = Report()
    r.line("allocation of a weekly mission availability to five subsystems")
    r.kv("mission availability", a, ".3f")
    r.line()
    # [start: solve]
    n = len(w)
    eq = m.alloc_equal(a, n)
    wt = m.alloc_weighted(a, w)
    r.line("subsystem  weight  equal share  weighted share")
    for i in range(n):
        r.line(f"{i + 1:>5}{w[i]:10d}{eq:13.5f}{wt[i]:16.5f}")
    prod_eq = eq ** n
    prod_wt = 1.0
    for x in wt:
        prod_wt *= x
    r.line()
    r.kv("product, equal", prod_eq, ".6f")
    r.kv("product, weighted", prod_wt, ".6f")
    r.kv("unavailability per subsystem, equal", 1 - eq, ".5f")
    r.kv("sum of the five (the 'add them' guess)", n * (1 - eq), ".5f")
    r.kv("mission unavailability", 1 - a, ".5f")
    # [end: solve]
    r.line()
    # a decomposition table: parent -> children, with a deliberate gap and a deliberate orphan
    parents = {"R1": ["R1.1", "R1.2"], "R2": ["R2.1"], "R3": []}
    orphans = ["R9.1"]
    widows = [p for p, k in parents.items() if not k]
    r.kv("parents with no child (widows)", len(widows), "d")
    r.kv("children with no parent (orphans)", len(orphans), "d")
    r.save("companion/ch41/expected/l_e_req.txt")
    return eq, wt


if __name__ == "__main__":
    main()
