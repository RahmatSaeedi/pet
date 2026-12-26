"""Lesson 8-b: Placzek transients below a monoenergetic source.

Pure scatterer (A = 1, 12, 16), constant Sigma_s, no absorption, source at
E0. The collision density times xi, i.e. xi Sigma_s phi(u) per unit lethargy
normalised to the source, tends to 1 (q = xi Sigma_s phi); for A > 1 it
oscillates first, with kinks at u = eps, 2 eps, ...
"""
from __future__ import annotations

import math

import numpy as np

from common import MASS_RATIO, model
from homayoun.report import Report, write_csv

AS = [1.0, MASS_RATIO["C-12"], MASS_RATIO["O-16"]]
NAME = dict(zip(AS, ["H", "C", "O"]))
U_MAX = 3.0
DU = 0.002


# [start: solve]
def solve():
    u = np.linspace(0.0, U_MAX, int(round(U_MAX / DU)) + 1)
    n = len(u) - 1
    src = np.zeros(n)
    src[0] = 1.0
    out = {}
    for A in AS:
        phi, q, _ = model.slowing_down(u, [(A, np.ones(n))], np.zeros(n), src)
        out[A] = model.xi(A) * phi            # xi Sigma_s phi with Sigma_s = 1
    mid = 0.5 * (u[:-1] + u[1:])
    return mid, out
# [end: solve]


def value_at(mid, y, uu):
    return float(np.interp(uu, mid, y))


def main():
    mid, out = solve()
    r = Report()
    r.line("xi Sigma_s phi(u) per source neutron (asymptote = 1)")
    r.line()
    probes = [0.05, 0.20, 0.30, 0.40, 0.60, 1.00, 2.00, 2.90]
    r.table(["u=ln(Esrc/E)"] + [NAME[A] for A in AS],
            [[f"{p:.2f}"] + [value_at(mid, out[A], p) for A in AS] for p in probes],
            ["s"] + [".4f"] * len(AS))
    r.line()
    for A in AS[1:]:
        e = model.max_lethargy_gain(A)
        y = out[A]
        r.kv(f"{NAME[A]}: eps", e, ".4f")
        a = model.alpha(A)
        r.kv(f"{NAME[A]}: peak below eps, numeric", float(np.max(y[(mid > 0.5 * e) & (mid < e)])), ".4f")
        r.kv(f"{NAME[A]}: peak below eps, exact", model.xi(A) / (1 - a) * a ** (-a / (1 - a)), ".4f")
        r.kv(f"{NAME[A]}: value at u=0+, exact", model.xi(A) / (1 - a), ".4f")
        r.kv(f"{NAME[A]}: |dev| beyond 3 eps", float(np.max(np.abs(y[mid > 3 * e] - 1.0))), ".4f")
    r.save("companion/ch08/expected/placzek.txt")
    e = model.max_lethargy_gain(AS[1])
    write_csv("diagrams/data/ch08-placzek-marks.csv", ["x1", "x2", "y"],
              [[e, 2 * e, 0.4], [e, 2 * e, 1.4]])
    keep = np.arange(5, len(mid), 5)          # bin 0 holds the source
    write_csv("diagrams/data/ch08-placzek.csv", ["u", "h", "c", "o"],
              [[mid[i], out[AS[0]][i], out[AS[1]][i], out[AS[2]][i]] for i in keep])


if __name__ == "__main__":
    main()
