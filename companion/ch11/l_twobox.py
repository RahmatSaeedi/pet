"""Lesson 11-c-twobox: importance in a two-zone toy reactor (A-215).

M[i][j] = mean number of next-generation neutrons born in zone i per
neutron of zone j (zones: 0 centre, 1 edge). n_{g+1} = M n_g
(eq-ch11-gen-matrix). The dominant eigenvalue is k; the right eigenvector
is the population shape; the left eigenvector (row u with u M = k u,
eq-ch11-left) is the importance. A neutron started in zone j has, after
many generations, k^g u_j / (u . v) descendants per unit of shape v
(eq-ch11-imp-limit): the ratio of descendants of an edge neutron to those
of a centre neutron tends to u_edge / u_centre.
"""
from __future__ import annotations

import math

import numpy as np

from common import R
from homayoun.report import Report


# [start: solve]
def eigen(M):
    """Dominant k of a 2 x 2 matrix, right (v) and left (u) vectors,
    each scaled so that its centre entry is 1."""
    (a, b), (c, d) = M
    tr, det = a + d, a * d - b * c
    k = tr / 2 + math.sqrt(tr * tr / 4 - det)
    k2 = tr / 2 - math.sqrt(tr * tr / 4 - det)
    v = (1.0, (k - a) / b)           # (a - k) v0 + b v1 = 0
    u = (1.0, (k - a) / c)           # u0 (a - k) + u1 c = 0
    return k, k2, v, u


def generations(M, start, n):
    """Population vectors of generations 0..n from one neutron."""
    M = np.array(M, float)
    pop = [np.array(start, float)]
    for _ in range(n):
        pop.append(M @ pop[-1])
    return pop
# [end: solve]


def main():
    M = R("ch11.twobox_matrix")
    k, k2, v, u = eigen(M)
    r = Report()
    r.line("Toy matrix M (row: zone of the child, column: zone of the parent)")
    r.line(f"  centre: {M[0][0]:.2f} {M[0][1]:.2f}   edge: {M[1][0]:.2f} "
           f"{M[1][1]:.2f}")
    r.kv("trace, determinant", f"{M[0][0] + M[1][1]:.2f}, "
         f"{M[0][0] * M[1][1] - M[0][1] * M[1][0]:.4f}")
    r.kv("dominant k", k, ".5f")
    r.kv("second eigenvalue", k2, ".5f")
    r.kv("ratio of the two eigenvalues", k2 / k, ".4f")
    r.kv("population shape v (edge/centre)", v[1], ".4f")
    r.kv("importance u (edge/centre)", u[1], ".4f")
    r.line()
    n = 10
    pc = generations(M, (1, 0), n)
    pe = generations(M, (0, 1), n)
    rows = []
    for g in range(n + 1):
        tc, te = pc[g].sum(), pe[g].sum()
        rows.append([g, pc[g][0], pc[g][1], pe[g][0], pe[g][1], te / tc])
    r.line("One neutron at the start: descendants in each zone")
    r.table(["gen", "C->centre", "C->edge", "E->centre", "E->edge",
             "E total/C total"], rows,
            ["d", ".4f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("A small absorber removes 1 % of the children of one zone:")
    rows = []
    for j, name in ((0, "centre"), (1, "edge")):
        Mp = [row[:] for row in M]
        for i in range(2):
            Mp[i][j] *= 0.99
        kp = eigen(Mp)[0]
        dM_v = [(Mp[i][j] - M[i][j]) * v[j] for i in range(2)]
        first = (u[0] * dM_v[0] + u[1] * dM_v[1]) / (u[0] * v[0] + u[1] * v[1])
        rows.append([name, kp - k, first, v[j] * u[j]])
    r.table(["zone", "exact dk", "first-order dk", "v_j u_j"], rows,
            ["s", ".6f", ".6f", ".4f"])
    r.line()
    r.line("Shape sequence: start from (1, 1), multiply, divide by the centre")
    cols = []
    for A in (M, [list(t) for t in zip(*M)]):
        x, out = np.ones(2), [1.0]
        for _ in range(5):
            x = np.array(A, float) @ x
            x = x / x[0]
            out.append(x[1])
        cols.append(out)
    r.table(["step", "population edge/centre", "importance edge/centre"],
            [[i, a, b] for i, (a, b) in enumerate(zip(*cols))], ["d", ".4f", ".4f"])
    # the loss that each absorber causes alone and together
    half = 0.5                                     # share of the children removed
    def worth(*zones):
        Mp = np.array(M, float)
        for j in zones:
            Mp[:, j] *= 1 - half
        return 1 / k - 1 / eigen(Mp)[0]            # change of reactivity
    a, b, ab = worth(0), worth(1), worth(0, 1)
    r.line()
    r.line(f"Absorbers that remove {100 * half:.0f} % of the children: drho")
    r.table(["absorber in", "drho"],
            [["centre", a], ["edge", b], ["sum of the two", a + b],
             ["both together", ab]], ["s", ".3f"])
    r.kv("together / sum", ab / (a + b), ".2f")
    r.save("companion/ch11/expected/l_twobox.txt")


if __name__ == "__main__":
    main()
