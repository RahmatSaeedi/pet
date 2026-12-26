"""Lesson sec-ch43-e-adjacency: the affinity matrix and the travel objective
J(pi) = sum_f w_f sum_pairs trips * distance, for two named arrangements
(A-840 ... A-842). Output: expected/l_e2_adjacency.txt"""
import numpy as np
import common as c
from common import Report, m

LAY_A = [list("RCP"), list("FTW"), list("LMA")]
LAY_B = [list("ATF"), list("RPC"), list("WML")]


def affinity():
    """Symmetric 11x11 matrix of weighted trips: M[i,j] = sum_f w_f trips_f(i,j)."""
    w = c.m.weights()
    M = np.zeros((11, 11))
    for f, i, j, n in c.m.flow_pairs():
        M[i, j] += w[f] * n
        M[j, i] += w[f] * n
    return M


def main():
    r = Report()
    names = c.m.nodes()
    M = affinity()
    # [start: solve]
    rows = []
    for lay in (LAY_A, LAY_B):
        p = c.m.perm_from_grid(lay)
        xy = c.m.positions(p)
        j = sum(M[i, k] * (abs(xy[i][0] - xy[k][0]) + abs(xy[i][1] - xy[k][1]))
                for i in range(11) for k in range(i + 1, 11))
        rows.append((p, j))
    # [end: solve]
    r.line("affinity row sums (weighted trips per day through each node)")
    r.table(["node"] + ["sum"], [[names[i], M[i].sum()] for i in range(11)], ["", ".1f"])
    r.line()
    for (p, j), nm in zip(rows, ("A construction order", "B hand zoning")):
        r.line(nm + ":  " + " / ".join("".join(row) for row in c.m.grid_from_perm(p)))
        r.kv("  J", j, ".2f")
        r.kv("  check with travel_cost", c.m.travel_cost(p), ".2f")
        for f, v in c.m.cost_by_flow(p).items():
            r.kv("    " + f, v, ".1f")
    r.line()
    r.kv("top affinity pair", M[:9, :9].max(), ".1f", names[int(np.argmax(M[:9, :9]) // 9)] + "-" + names[int(np.argmax(M[:9, :9]) % 9)])
    r.line()
    r.line("the twelve largest affinities, distances (modules) and terms M*d")
    pr = sorted(((M[i, k], i, k) for i in range(11) for k in range(i + 1, 11)), reverse=True)
    xa, xb = (c.m.positions(c.m.perm_from_grid(L)) for L in (LAY_A, LAY_B))
    dist = lambda x, i, k: abs(x[i][0] - x[k][0]) + abs(x[i][1] - x[k][1])
    rws, sa, sb = [], 0.0, 0.0
    for v, i, k in pr[:12]:
        da, db = dist(xa, i, k), dist(xb, i, k)
        sa += v * da
        sb += v * db
        rws.append([names[i] + "-" + names[k], v, da, db, v * da, v * db])
    r.table(["pair", "M", "dA", "dB", "M dA", "M dB"], rws,
            ["", ".1f", "d", "d", ".1f", ".1f"])
    r.kv("sum of these twelve terms, A", sa, ".1f")
    r.kv("sum of these twelve terms, B", sb, ".1f")
    r.kv("remaining 22 pairs, A", rows[0][1] - sa, ".1f")
    r.kv("remaining 22 pairs, B", rows[1][1] - sb, ".1f")
    r.kv("pairs with any flow", len(pr and [x for x in pr if x[0] > 0]), "d")
    r.kv("sum of all affinities", sum(x[0] for x in pr), ".1f")
    r.save(c.OUT + "l_e2_adjacency.txt")


if __name__ == "__main__":
    main()
