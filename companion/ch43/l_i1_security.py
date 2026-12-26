"""Lesson sec-ch43-i-security: graded protection as a need-to-access rule over
ABSTRACT levels (A-854). No place, distance, barrier or detection element is
modelled. Output: expected/l_i1_security.txt"""
import common as c
from common import Report, m


def main():
    s = c.m.reg("security_levels")
    za = c.m.reg("zone_attributes")["access_level"]
    r = Report()
    # [start: solve]
    codes = c.m.reg("units")["codes"]
    rows = []
    for role, tasks in s["role_tasks"].items():
        need = max(za[u] for u in tasks)
        reach = [u for u in codes if za[u] <= need]
        extra = len(reach) - len(tasks)
        rows.append([role, len(tasks), need, len(reach), extra])
    # [end: solve]
    r.table(["role", "tasks", "level", "reach", "excess"], rows,
            ["", "d", "d", "d", "d"])
    r.line("(level = highest unit level among the tasks; reach = units at or below it)")
    r.line()
    n_tasks = sum(row[1] for row in rows)
    n_reach = sum(row[3] for row in rows)
    r.kv("role-unit pairs needed (per-unit list)", n_tasks, "d")
    r.kv("role-unit pairs opened by graded levels", n_reach, "d")
    r.kv("excess pairs of the graded scheme", n_reach - n_tasks, "d")
    r.kv("pairs opened if every role had full access", 9 * len(rows), "d")
    r.kv("graded scheme as share of full access", n_reach / (9 * len(rows)), ".3f")
    r.kv("per-unit list as share of full access", n_tasks / (9 * len(rows)), ".3f")
    counts = {}
    for u in codes:
        counts.setdefault(za[u], []).append(u)
    for lv in sorted(counts):
        r.kv(f"units at level {lv}", len(counts[lv]), "d", "".join(counts[lv]))
    r.save(c.OUT + "l_i1_security.txt")


if __name__ == "__main__":
    main()
