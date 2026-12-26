"""Chapter 5 lesson: availability from failure and repair times (eq-ch05-mtbf)
for the on-site cyclotron, and what each repair-time case means in failures
per year and FDG patients affected (Chapter 1 daily need)."""
from __future__ import annotations

from common import data, model, fdg_need_per_year
from homayoun.report import Report


# [start: solve]
def solve():
    mtbf = data.reg("ram.cyclotron_mtbf_d")
    wd = data.reg("campus.work_days")
    per_day = fdg_need_per_year() / wd
    rows = []
    for mttr in data.reg("ram.cyclotron_mttr_d"):
        a = model.availability_from_mtbf(mtbf, mttr)
        failures = wd / (mtbf + mttr)
        rows.append((mttr, a, failures, (1 - a) * wd, (1 - a) * wd * per_day))
    return mtbf, rows
# [end: solve]


def main():
    mtbf, rows = solve()
    r = Report()
    r.line(f"Cyclotron MTBF {mtbf:.0f} working days")
    r.line()
    r.table(["MTTR d", "avail.", "failures/a", "days lost/a", "patients/a"],
            [list(x) for x in rows], [".1f", ".4f", ".1f", ".1f", ".0f"])
    r.save("companion/ch05/expected/mtbf.txt")


if __name__ == "__main__":
    main()
