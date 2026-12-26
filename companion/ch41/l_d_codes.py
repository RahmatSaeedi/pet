"""Lesson sec-ch41-d-codes: the code map by class and discipline, as a table with
holes, and how many editions pass during a project (A-805). The designations and
editions are read from research/source-register.md (verification column as written).
Output: expected/l_d_codes.txt"""
import re
import common as c
from common import Report, ROOT

# year of the current edition and of the edition it superseded, as printed in the
# register's edition column (read 2026-12-03): (designation, current, previous, register row start)
EDITIONS = [("ASME BPVC Section III", 2025, 2023), ("ACI CODE-349-23", 2023, 2013),
            ("ASCE/SEI 43-19", 2019, 2005), ("IEEE 603-2018", 2018, 2009),
            ("ASME AG-1-2023", 2023, 2019)]


def register_rows():
    rows = {}
    for ln in open(ROOT + "/research/source-register.md", encoding="utf-8"):
        if not ln.startswith("|"):
            continue
        cells = [x.strip() for x in ln.strip().strip("|").split("|")]
        if len(cells) >= 9:
            rows[cells[0]] = cells[-1]
    return rows


def main():
    v = c.reg("code_map")
    rows = register_rows()
    r = Report()
    r.line("comparator code by discipline and class (teaching map, A-805)")
    r.line()
    # [start: solve]
    order = v["classes"][:3]
    need = v["needed_from_class"]
    cells = holes = holecells = 0
    r.line("discipline                   comparator"
           "                    in register")
    for d in v["disciplines"]:
        comp = v["comparators"][d]
        found = comp != "none" and comp in rows
        if comp == "none":
            holes += 1
        label = rows.get(comp, "-").split()[0] if comp != "none" else "-"
        r.line(f"{d:<28} {comp:<29} {label}")
        n = order.index(need[d]) + 1
        cells += n
        if not found:
            holecells += n
    r.line()
    r.kv("cells (class x discipline) needing a code", cells, "d")
    r.kv("cells with a comparator in the register", cells - holecells, "d")
    r.kv("cells with none (disciplines)", holecells, "d")
    r.kv("disciplines with none", holes, "d")
    r.line()
    T = v["project_years"]
    r.line("designation          cycle (a)  editions in an 8-a project")
    for nm, cur, prev in EDITIONS:
        cyc = float(cur - prev)
        r.line(f"{nm:<22}{cyc:8.0f}{T / cyc:16.2f}")
    # [end: solve]
    r.save("companion/ch41/expected/l_d_codes.txt")
    return rows, cells, holes


if __name__ == "__main__":
    main()
