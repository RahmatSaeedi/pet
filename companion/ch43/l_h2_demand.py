"""Lesson sec-ch43-h-demand: PET exam demand, scanners needed, and the floor
area they imply under three growth scenarios (A-851, A-004).
Output: expected/l_h2_demand.txt"""
import math
import common as c
from common import Report, m


def main():
    d = c.m.reg("demand_scenarios")
    cap = d["scanner_capacity_per_a"]
    a_s = c.m.reg("expansion_costs")["expansion_area_per_scanner_m2"]
    r = Report()
    r.kv("catchment population", c.data.reg("campus.catchment_population"), ".0f")
    r.kv("population growth", c.data.reg("campus.population_growth"), ".3f", "1/a")
    r.kv("base exam rate", d["base_exam_rate_per_1000"], ".1f", "per 1000")
    r.kv("campus share", d["campus_share"], ".2f")
    r.kv("scanner capacity", cap, ".0f", "exams/a")
    r.line()
    # [start: solve]
    years = [0, 5, 10, 15, 20]
    rows = []
    for scn in ("low", "base", "high"):
        for t in years:
            e = c.m.demand(scn, t)
            grow = (1 + d["exam_rate_growth_per_a"][scn]) ** t
            rate = d["base_exam_rate_per_1000"] * grow
            need = c.m.scanners_needed(scn, t)
            rows.append([scn, t, rate, e, e / cap, need])
    # [end: solve]
    r.table(["scenario", "year", "per 1000", "exams/a", "e/cap", "scanners"], rows,
            ["", "d", ".2f", ".0f", ".2f", "d"])
    r.line()
    for scn in ("low", "base", "high"):
        t3 = next(t for t in range(0, 41) if c.m.scanners_needed(scn, t) >= 3)
        t4 = next(t for t in range(0, 41) if c.m.scanners_needed(scn, t) >= 4)
        r.kv(f"year of 3rd / 4th scanner, {scn}", f"{t3} / {t4}")
    r.kv("added floor area per scanner", a_s, ".0f", "m2")
    n20 = c.m.scanners_needed("high", 20)
    r.kv("added area to year 20, high", (n20 - 2) * a_s, ".0f", "m2")
    r.kv("exam rate at year 20, high, per 1000", d["base_exam_rate_per_1000"] * (1 + d["exam_rate_growth_per_a"]["high"]) ** 20, ".2f")
    r.kv("OECD observed range per 1000", "1.2 - 31.1")
    r.kv("planning anchor HHS 11 scans/scanner/a", 2000, ".0f")
    r.save(c.OUT + "l_h2_demand.txt")


if __name__ == "__main__":
    main()
