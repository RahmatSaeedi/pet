"""Lesson sec-ch43-f-unavoidable: (a) chords on a perimeter cross exactly when
their endpoints interleave; expected crossings of random door orders; (b) bridges
of the zone graph are shared by every pair of flows that use them; (c) the price
of removing the shared segments one by one (A-843, A-853).
Output: expected/l_f2_unavoidable.txt"""
import itertools
import common as c
from common import Report, m


def bfs_path(edges, src, dst, ban_nodes=(), ban_edges=()):
    adj = {}
    for a, b in edges:
        if (a, b) in ban_edges or (b, a) in ban_edges:
            continue
        if a in ban_nodes or b in ban_nodes:
            continue
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    prev = {src: None}
    q = [src]
    for u in q:
        for v in adj.get(u, ()):
            if v not in prev:
                prev[v] = u
                q.append(v)
    p, u = [], dst
    while u is not None:
        p.append(u)
        u = prev[u]
    return p[::-1]


def edge_set(p):
    return {tuple(sorted(x)) for x in zip(p, p[1:])}


def main():
    r = Report()
    K, ko = c.m.conflict_K()
    kidx = {f: k for k, f in enumerate(ko)}
    # (a) interleaving over all door orders
    flows = ["people", "material", "product", "waste"]
    pairs = list(itertools.combinations(flows, 2))
    wsum = sum(K[kidx[a], kidx[b]] for a, b in pairs)
    tot = n = 0
    zero = bare = 0
    # [start: solve]
    for order in itertools.permutations(range(8)):
        pos = {k: order[k] for k in range(8)}   # endpoint k at slot pos[k]
        ch = {f: (pos[2 * i], pos[2 * i + 1]) for i, f in enumerate(flows)}
        hit = [(a, b) for a, b in pairs
               if c.m.chords_interleave(*ch[a], *ch[b])]
        s = sum(K[kidx[a], kidx[b]] for a, b in hit)
        tot += s
        n += 1
        zero += (s == 0)           # zero WEIGHTED score
        bare += (len(hit) == 0)    # no interleaving at all
    # [end: solve]
    r.kv("door orders", n, "d")
    r.kv("sum of K over the 6 flow pairs", wsum, ".0f")
    r.kv("mean weighted crossings", tot / n, ".4f")
    r.kv("sum K / 3 (expected)", wsum / 3, ".4f")
    r.kv("orders with zero weighted score", zero, "d", f"({zero / n:.4f})")
    r.kv("orders with no interleaving at all", bare, "d", f"({bare / n:.4f})")
    r.line()
    z = c.m.reg("zone_graph")
    r.line("bridges of the zone graph (edges every route of the flow must use)")
    br = {f: set(map(tuple, map(sorted, c.m.zone_bridges(f)))) for f in z["flows"]}
    for f, b in br.items():
        r.line(f"  {f:14s} " + " ".join(f"{x}-{y}" for x, y in sorted(b)))
    shared = br["product_out"] & br["waste_out"]
    r.kv("bridges shared by product and waste", len(shared), "d", " ".join(f"{x}-{y}" for x, y in sorted(shared)))
    r.line()
    E = [tuple(e) for e in z["edges"]]
    opts = [("base: product through CTRL", E, ("CTRL",), (), ()),
            ("1 product avoids CTRL", E, (), ("CTRL",), ()),
            ("2 + waste exit CTRL-EXT", E + [("CTRL", "EXT")], (), ("CTRL",), (("SUP", "EXT"),)),
            ("3 + waste port A-CTRL", E + [("CTRL", "EXT"), ("A", "CTRL")], (), ("CTRL",), (("A", "B"),))]
    rows = []
    for name, es, _, ban_prod, ban_w_edges in opts:
        pp = bfs_path(es, "A", "EXT", ban_nodes=ban_prod)
        wban = ban_w_edges
        pw = bfs_path(es, "A", "EXT", ban_nodes=("D", "C"), ban_edges=wban)
        sh = edge_set(pp) & edge_set(pw)
        locks = (len(pp) - 1) * z["trips_per_day"]["product_out"] + (len(pw) - 1) * z["trips_per_day"]["waste_out"]
        ps = edge_set(["EXT", "SUP", "D", "C", "B"])
        use = {"people": ps, "material": ps, "product": edge_set(pp), "waste": edge_set(pw)}
        s4 = sum(K[kidx[a], kidx[b]] * len(use[a] & use[b]) for a, b in pairs)
        rows.append([name, len(pp) - 1, len(pw) - 1, len(sh), 3 * len(sh), s4, locks])
    r.table(["option", "Lp", "Lw", "shared", "score", "all 4 flows", "cycles/d"], rows,
            ["", "d", "d", "d", "d", ".0f", "d"])
    r.line()
    cnt = {}
    for q in itertools.permutations(range(6)):
        k = sum(c.m.chords_interleave(q[a], q[3 + u], q[b], q[3 + v])
                for (a, u), (b, v) in itertools.combinations(itertools.product(range(3), range(3)), 2)
                if a != b and u != v)
        cnt[k] = cnt.get(k, 0) + 1
    r.kv("three houses, three wells on ONE corridor: crossings: door orders", "  ".join(f"{k}:{v}" for k, v in sorted(cnt.items())))
    r.save(c.OUT + "l_f2_unavoidable.txt")


if __name__ == "__main__":
    main()
