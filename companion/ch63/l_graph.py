r"""Lessons g-graph and g-branch of Chapter 63: whom a change may touch, and whom it touches.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

G = c.GRF
NODES, EDGES, PA = G["nodes"], [tuple(e) for e in G["edges"]], G["p_affect"]


def mixed(src):
    """Same mean chance per arrow, but the change is small or large for ALL arrows together."""
    (a, b), w = G["p_common"], G["q_common"]
    (P1, d1), (P2, d2) = m.spread_exact(NODES, EDGES, a, src), m.spread_exact(NODES, EDGES, b, src)
    return {n: (1 - w) * P1[n] + w * P2[n] for n in NODES}, [(1 - w) * x + w * y for x, y in zip(d1, d2)]


def random_graphs(p, n_graph=300, rep=400, seed=6340):
    """Share of the reachable documents that a change touches on average, over graphs of other sizes and shapes."""
    rnd = random.Random(seed)
    out = []
    while len(out) < n_graph:
        n, k = rnd.randint(10, 30), rnd.uniform(1.0, 2.5)
        adj = [[v for v in range(n) if v != u and rnd.random() < k / (n - 1)] for u in range(n)]

        def go(live):
            seen, st = {0}, [0]
            while st:
                for v in adj[st.pop()]:
                    if v not in seen and (live or rnd.random() < p):
                        seen.add(v)
                        st.append(v)
            return len(seen) - 1
        reach = go(True)
        if reach >= 4:
            out.append(sum(go(False) for _ in range(rep)) / rep / reach)
    return sorted(out)


def main():
    r = Report()
    A = m.adjacency(NODES, EDGES)
    w = NODES.index("WALL")
    lev = m.bfs_levels(A, w)
    r.line("g-graph: the drawing of the wall changes (A-1250)")
    r.kv("documents, arrows", f"{len(NODES)}, {len(EDGES)}")
    for d in range(1, 5):
        r.line(f"  {d} arrow(s) away: " + " ".join(NODES[i] for i in range(len(NODES)) if lev.get(i) == d))
    r.kv("documents within reach", len(lev) - 1, ".0f")
    r.save(c.out("l_graph"))

    r = Report()
    P, dist = m.spread_exact(NODES, EDGES, PA, "WALL")
    Pm, dm = mixed("WALL")
    r.line("g-branch: chance that a document must change, 0.3 per arrow, exact")
    r.table(["document", "independent arrows", "small or large change"], [[n, P[n], Pm[n]] for n in NODES if P[n] > 0 and n != "WALL"],
            ["", ".4f", ".4f"])
    mean = sum(k * x for k, x in enumerate(dist))
    r.kv("mean number touched", f"{mean:.3f}, {sum(k * x for k, x in enumerate(dm)):.3f}")
    r.kv("nobody touched", f"{dist[0]:.4f}, {dm[0]:.4f}")
    r.kv("six or more touched", f"{sum(dist[6:]):.4f}, {sum(dm[6:]):.4f}")
    paths = m.simple_paths(NODES, EDGES, "WALL", "AB")
    bound = sum(PA ** (len(x) - 1) for x in paths)
    r.kv("paths wall -> as-built file, their sum", f"{len(paths)}, {bound:.4f}")
    r.line("lengths: " + " ".join(str(x) for x in sorted(len(y) - 1 for y in paths)))
    rows = []
    for p in (.15, .3, .45, .6):
        Q, dd = m.spread_exact(NODES, EDGES, p, "WALL")
        rows.append([p, sum(k * x for k, x in enumerate(dd)), Q["AB"], sum(p ** (len(x) - 1) for x in paths)])
    r.table(["p", "mean touched of 9", "as-built file", "sum over paths"], rows, [".2f", ".3f", ".4f", ".4f"])
    r.line("other graphs (10 to 30 documents, 1 to 2.5 arrows from each), 300 of each:")
    rows = []
    for p in (.15, .3, .45, .6):
        x = random_graphs(p)
        rows.append([p, x[len(x) // 2], x[-1], sum(v < .5 for v in x) / len(x)])
    r.table(["p", "median touched/reachable", "largest", "below one half"], rows, [".2f", ".3f", ".3f", ".3f"])
    Ps, _ = m.spread_exact(NODES, EDGES, PA, "SHD")
    r.kv("change of the shield calculation: as-built file", Ps["AB"], ".5f")
    lamt = c.WAL["lambda_new_cm"]
    r.kv("doubling of the source adds, cm", lamt * math.log(2), ".2f")
    r.kv("  of 216 cm, per cent", 100 * lamt * math.log(2) / c.WAL["new_cm"], ".1f")
    mc = m.simulate_spread(A, PA, w, G["mc_n"], G["mc_seed"])
    r.kv("sampled mean number touched", f"{mc[0]:.4f} +- {mc[1]:.4f}")
    r.save(c.out("l_branch"))
    c.publish(we1_pab=Ps["AB"], gr_lambda=m.spectral_radius(A), gr_mean=mean, gr_mc=mc[0], gr_mc_se=mc[1], gr_ab=P["AB"], gr_ab_bound=bound)


if __name__ == "__main__":
    main()
