"""Lesson h-ratio: cadmium ratio R_Cd = 1 + f/Q0 of four flux monitors
(Hogdahl convention, F_Cd = 1, Q0 = I0/sigma0 from the data file) at the
f values of the four teaching positions, and the sensitivity of f to R_Cd,
df/f = [R/(R-1)] dR/R. Plot data: R_Cd against f on a log grid."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

MON = ["Au-197", "Co-59", "In-115", "Zr-96"]


# [start: solve]
def q0(nuc):
    return inp.xs(nuc, "I_g") / inp.xs(nuc, "sigma_g")


def solve():
    fs = [p["f"] for p in inp.positions()]
    rows = []
    for n in MON:
        rr = [m.cd_ratio(1.0, q0(n), f) for f in fs]
        amp = [r / (r - 1.0) for r in rr]          # (df/f) / (dR/R)
        rows.append((n, q0(n), rr, amp))
    return fs, rows
# [end: solve]


def main():
    fs, rows = solve()
    r = Report()
    r.line("Cadmium ratio R_Cd = 1 + f/Q0 at the four teaching positions")
    r.line("and the amplification R/(R-1) of a relative error of R_Cd in f")
    r.line()
    heads = [f"f={f:g}" for f in fs]
    r.table(["monitor", "Q0"] + heads, [[n, q] + rr for n, q, rr, _ in rows],
            ["s", ".4g"] + [".3f"] * len(fs))
    r.line()
    r.table(["monitor"] + [f"R/(R-1) {h}" for h in heads],
            [[n] + a for n, _, _, a in rows], ["s"] + [".2f"] * len(fs))
    r.save("companion/ch06/expected/lesson_ghi_cdratio.txt")
    f = np.logspace(0, np.log10(200.0), 121)
    write_csv("diagrams/data/ch06-cdratio.csv",
              ["f", "au", "co", "inn", "zr96"],
              [[x] + [m.cd_ratio(1.0, q0(n), x) for n in MON] for x in f],
              ".5g")


if __name__ == "__main__":
    main()
