"""WE 40-2: filling a jurisdiction-register template for a FICTIONAL regulator
(A-795). Output: expected/we2_jurisdiction.txt"""
import collections
import common as c
from common import Report


def analyse():
    v = c.reg("fictional_regulator")
    stg = c.reg("stage_maturity")["stages_en"]
    rows = v["rows"]
    cnt = collections.Counter(x["state"] for x in rows)
    blocking = [x for x in rows if x["state"] == "blank" and x["needed_by"] <= 1]
    later = [x for x in rows if x["state"] == "blank" and x["needed_by"] > 1]
    return v, stg, rows, cnt, blocking, later


def main():
    v, stg, rows, cnt, blocking, later = analyse()
    r = Report()
    r.line("jurisdiction register of a fictional regulator (not any real one)")
    r.line()
    # [start: solve]
    r.line("id    needed by       state")
    for x in rows:
        r.line(f"{x['id']:<5} {stg[x['needed_by']]:<15} {x['state']}")
    r.line()
    n = len(rows)
    r.kv("rows", n, "d")
    r.kv("filled", cnt["filled"], "d")
    r.kv("blank", cnt["blank"], "d")
    r.kv("named only (interface exists, content out of scope)",
         cnt["named_only"], "d")
    r.kv("filled / (rows - named only)",
         cnt["filled"] / (n - cnt["named_only"]), ".3f")
    r.kv("blank rows needed by the application", len(blocking), "d")
    r.kv("blank rows needed only later", len(later), "d")
    # [end: solve]
    r.save("companion/ch40/expected/we2_jurisdiction.txt")


if __name__ == "__main__":
    main()
