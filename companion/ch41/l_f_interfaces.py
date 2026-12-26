"""Lesson sec-ch41-f-interfaces: the N-squared matrix, its density, and strongly connected
blocks (design iteration). Two matrices: the book's own chapter-to-chapter reads
(snapshot 2026-12-03) and the ten-system campus list of A-810.
Output: expected/l_f_interfaces.txt"""
import common as c
from common import Report, m


def book_edges():
    pairs = c.snap()["handover"]["read_pairs"]
    ids = sorted({int(x[2:]) for p in pairs for x in p[:2]})
    ix = {n: i for i, n in enumerate(ids)}
    return ids, [(ix[int(p[1][2:])], ix[int(p[0][2:])]) for p in pairs]   # producer -> consumer


def main():
    r = Report()
    ids, edges = book_edges()
    n = len(ids)
    # [start: solve]
    c.header(r, "the book's own N-squared matrix (producer -> reader)")
    r.kv("chapters in at least one pair", n, "d")
    r.kv("possible directed interfaces n(n-1)", n * (n - 1), "d")
    r.kv("interfaces used", len(edges), "d")
    r.kv("density", len(edges) / (n * (n - 1)), ".4f")
    blocks = [g for g in m.scc(n, edges) if len(g) > 1]
    r.kv("strongly connected blocks of 2+ chapters", len(blocks), "d")
    below = sum(1 for a, b in edges if ids[a] < ids[b])
    r.kv("pairs where the producer is the earlier chapter", below, "d")
    out = {}
    inn = {}
    for a, b in edges:
        out[ids[a]] = out.get(ids[a], 0) + 1
        inn[ids[b]] = inn.get(ids[b], 0) + 1
    top = sorted(out.items(), key=lambda x: -x[1])[:3]
    r.line("most-read:  " + ", ".join(f"ch{k} ({v})" for k, v in top))
    topc = sorted(inn.items(), key=lambda x: -x[1])[:3]
    r.line("widest readers: " + ", ".join(f"ch{k} ({v})" for k, v in topc))
    # [end: solve]
    r.line()
    v = c.reg("interfaces")
    ns = len(v["systems_en"])
    e = [tuple(x) for x in v["edges"]]
    r.line("campus systems (A-810)")
    r.kv("systems", ns, "d")
    r.kv("directed interfaces listed", len(e), "d")
    r.kv("density", len(e) / (ns * (ns - 1)), ".4f")
    g = m.scc(ns, e)
    names = v["systems_en"]
    for b in g:
        if len(b) > 1:
            r.line(f"block of {len(b)}: " + ",".join(names[i] for i in b))
    big = max(g, key=len)
    r.line("single feedback edges whose removal shrinks the largest block:")
    for ed in e:
        rest = [x for x in e if x != ed]
        gg = m.scc(ns, rest)
        if len(max(gg, key=len)) < len(big):
            r.line(f"  {names[ed[0]]} -> {names[ed[1]]}: block {len(big)} -> {len(max(gg, key=len))}")
    r.save("companion/ch41/expected/l_f_interfaces.txt")


if __name__ == "__main__":
    main()
