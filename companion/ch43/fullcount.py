"""Vectorised crossing score of all 9! campus layouts with the greedy routing
rule of model.route_all (same order of flows, same tie break: first path found).
Edges of the street grid are bits of a 16-bit word, so a shared street segment is
one bit common to two flows. Checked against model.route_all in l_f3_pareto."""
import numpy as np

import common as c
from common import m

POP = np.array([bin(k).count("1") for k in range(1 << 16)], dtype=np.uint8)
PLACES = m.SLOTS + m.GATE_XY


def path_table():
    """(paths[a, b] = list of edge masks, edge index) for every pair of places."""
    ix, out = {}, {}
    for a, x in enumerate(PLACES):
        for b, y in enumerate(PLACES):
            ms = []
            if a != b:
                for p in m.mono_paths(x, y):
                    k = 0
                    for e in m.edges_of(p):
                        k |= 1 << ix.setdefault(e, len(ix))
                    ms.append(k)
            out[a, b] = ms
    assert len(ix) <= 16
    return out, ix


def scores(perms):
    """Greedy N_x of every layout in perms (perm[u] = slot of unit u)."""
    tab, _ = path_table()
    kmax = max(len(v) for v in tab.values())
    P = np.zeros((11, 11, kmax), dtype=np.uint16)
    ok = np.zeros((11, 11, kmax), dtype=bool)
    for (a, b), v in tab.items():
        P[a, b, :len(v)] = v
        ok[a, b, :len(v)] = True
    K, ko = m.conflict_K()
    kx = {f: i for i, f in enumerate(ko)}
    n = len(perms)
    use = {f: np.zeros(n, dtype=np.uint16) for f in m.FLOWS}
    place = [perms[:, u].astype(np.int64) for u in range(9)] + [np.full(n, 9), np.full(n, 10)]
    for f in m.FLOWS:
        for ff, i, j, _ in m.flow_pairs():
            if ff != f:
                continue
            a, b = place[i], place[j]
            best = np.full(n, 1e9)
            pick = np.zeros(n, dtype=np.uint16)
            for k in range(kmax):
                q = P[a, b, k]
                pen = np.zeros(n)
                for g in m.FLOWS:
                    w = K[kx[f], kx[g]]
                    if g != f and w:
                        pen += w * POP[q & use[g]]
                pen[~ok[a, b, k]] = 1e9
                t = pen < best - 1e-12
                best[t], pick[t] = pen[t], q[t]
            use[f] |= pick
    tot = np.zeros(n)
    for x, f in enumerate(m.FLOWS):
        for g in m.FLOWS[x + 1:]:
            tot += K[kx[f], kx[g]] * POP[use[f] & use[g]]
    return tot


def route_range(perm, starts=60, seed=43):
    """Lowest and highest N_x found by changing one trip's shortest route at a
    time, from random starts: bounds of the true extremes, not the extremes."""
    tab, _ = path_table()
    K, ko = m.conflict_K()
    kx = {f: i for i, f in enumerate(ko)}
    xy = list(perm) + [9, 10]
    od = [(m.FLOWS.index(f), tab[xy[i], xy[j]]) for f, i, j, _ in m.flow_pairs()]
    W = [[K[kx[f], kx[g]] for g in m.FLOWS] for f in m.FLOWS]
    rng = np.random.default_rng(seed)

    def nx(ch):
        u = [0] * 6
        for (f, ps), k in zip(od, ch):
            u[f] |= ps[k]
        return sum(W[a][b] * bin(u[a] & u[b]).count("1") for a in range(6) for b in range(a + 1, 6))
    ext = []
    for sg in (1, -1):
        top = None
        for _ in range(starts):
            ch = [int(rng.integers(len(ps))) for _, ps in od]
            cur, moved = sg * nx(ch), True
            while moved:
                moved = False
                for t in rng.permutation(len(od)):
                    for k in range(len(od[t][1])):
                        old = ch[t]
                        if k == old:
                            continue
                        ch[t] = k
                        v = sg * nx(ch)
                        if v < cur or (v == cur and rng.random() < 0.3):
                            moved = moved or v < cur
                            cur = v
                        else:
                            ch[t] = old
            top = cur if top is None else min(top, cur)
        ext.append(sg * top)
    return ext
