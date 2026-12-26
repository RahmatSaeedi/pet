"""Lesson sec-ch43-d-gmp: GMP grades as nested zones; minimum boundary
crossings per flow on the abstract zone graph (A-853 zone_graph).
Output: expected/l_d1_gmp.txt"""
import common as c
from common import Report, m


def main():
    z = c.m.reg("zone_graph")
    r = Report()
    r.line("zone graph: " + " ".join(f"{a}-{b}" for a, b in z["edges"]))
    r.line()
    # [start: solve]
    cr = c.m.zone_crossings()
    rows, total = [], 0.0
    for f, (n, paths, trips) in cr.items():
        ends = z["flows"][f][0] + "->" + z["flows"][f][1]
        rows.append([f, ends, n, trips, n * trips, "-".join(paths[0])])
        total += n * trips
    # [end: solve]
    r.table(["flow", "from->to", "locks", "trips/d", "lock cycles/d", "path"], rows,
            ["", "", "d", "d", "d", ""])
    r.kv("lock cycles per day, all flows", total, ".0f")
    r.line()
    r.line("what each ban costs: locks with the ban / without it")
    for f in z["flows"]:
        free = len(c.m.zone_paths(f, ignore_ban=True)[0]) - 1
        r.kv("  " + f, cr[f][0], "d", f"(without ban {free})")
    r.save(c.OUT + "l_d1_gmp.txt")


if __name__ == "__main__":
    main()
