r"""Curves of the figures of Chapter 61.  Run from the project root: python -X utf8 companion/ch61/figdata.py"""
import math

import common as c
import puzzle as z
from homayoun.report import write_csv

if __name__ == "__main__":
    q = z.BASE
    A0, f = z.need(q), 2 ** (q["margin"] / q["T"])
    rows, last = [], None
    for i in range(0, 1301):
        d = i / 10
        v = (6 - z.served_one(A0, 0, d, q)[0], 6 - z.served_one(A0 * f, -20, d, q)[0])
        if v != last or i in (0, 1300):
            if last is not None:
                rows.append([d, *last])
            rows.append([d, *v])
            last = v
    write_csv("diagrams/data/ch61-late.csv", ["d", "exact", "margin"], rows)
    D, W = c.A("late")["delay_min"], c.A("late")["trips_per_100"]
    write_csv("diagrams/data/ch61-common.csv", ["b", "two"], [[b / 20, z.table(q, D, W, b / 20)["two"][0]] for b in range(21)])
    sh = c.values("shell")
    write_csv("diagrams/data/ch61-shell.csv", ["x", "narrow", "scatter"], [[0, 1, 1]] + [[int(x), v["narrow"], v["far"]] for x, v in sh.items()])
