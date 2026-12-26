"""WE 11-11 (A): what one-group thinking does to a worth map.

Three estimates of the relative worth of a small thermal absorber at the
positions P1 ... P5 (P1 = 1): (1) the two-group answer phi2 phi2+;
(2) the 'flux-squared' shortcut phi2^2 (treating the thermal group as if
it were self-adjoint); (3) a one-group HRR model built from collapsed
constants, where phi+ = phi exactly and the worth follows phi^2.
"""
from __future__ import annotations

from common import model, hrr_mesh, hrr_solution
from homayoun.report import Report
from targets import positions


def one_group_mesh():
    m = hrr_mesh()
    mats = [model.collapse_one_group(x) for x in m.mats]
    return m.with_mats(mats=mats)


# [start: solve]
def solve():
    s2 = hrr_solution()
    s1 = model.solve(one_group_mesh())
    pos = positions(s2["mesh"])
    rows = []
    for p, xy in pos.items():
        ph, pa = model.values_at(s2, *xy)
        f1, a1 = model.values_at(s1, *xy)
        rows.append([p, ph[1] * pa[1], ph[1] ** 2, f1[0] * a1[0]])
    ref = rows[0][1:]
    rel = [[r[0]] + [v / v0 for v, v0 in zip(r[1:], ref)] for r in rows]
    return s2["k"], s1["k"], rel
# [end: solve]


def main():
    k2, k1, rel = solve()
    r = Report()
    r.kv("k, two-group model", k2, ".5f")
    r.kv("k, one-group model", k1, ".5f")
    r.line("Relative worth of a small thermal absorber (P1 = 1):")
    r.table(["pos", "2g phi2 phi2+", "shortcut phi2^2", "1g phi^2"],
            rel, ["s", ".3f", ".3f", ".3f"])
    r.save("companion/ch11/expected/we11_onegroup.txt")


if __name__ == "__main__":
    main()
