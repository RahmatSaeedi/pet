"""Lesson e-way: wayfinding as decision-point counting on a toy plan."""
import itertools
import math

import common as c
import model as m
from homayoun.report import Report

W = c.R("wayfinding")
cb, sf, v, det = W["c_error_per_bit"], W["sign_factor"], W["walk_speed_m_s"], W["detour_s"]
r = Report()
r.line("error probability of one decision with k branches: p = c log2(k)")
for k in (2, 3, 4, 5, 8):
    r.line(f"  k={k}: bits {math.log2(k):.3f}  p = {m.decision_error(k, cb):.4f}  signed {m.decision_error(k, cb, True, sf):.4f}")
r.line()
# toy plan: nodes with (k, signed); two routes between the same ends
A_route = (80.0, [(3, False), (2, False), (4, False), (3, False), (2, False), (3, False)])
B_route = (120.0, [(2, True), (3, True)])
r.line("route    length  decisions  sum p    success   E[time] s  extra s")
for name, (L, nodes) in (("A short", A_route), ("B long", B_route)):
    succ, t, sp = m.route_stats(L, nodes, cb, sf, v, det)
    r.line(f"{name:<8} {L:6.0f} {len(nodes):9d} {sp:8.4f} {succ:9.4f} {t:10.2f} {sp * det:8.2f}")
sa = m.route_stats(*A_route, cb, sf, v, det)
sb = m.route_stats(*B_route, cb, sf, v, det)
r.kv("time difference B - A", sb[1] - sa[1], ".2f", "s")
r.kv("A faster in the error-free case by", (120 - 80) / v, ".2f", "s")
r.kv("break-even detour time for A = B", (120 - 80) / v / (sa[2] - sb[2]), ".2f", "s")
r.line()
# the same two routes with signage on A as well
A_signed = (80.0, [(k, True) for k, _ in A_route[1]])
ss = m.route_stats(*A_signed, cb, sf, v, det)
r.kv("A with every decision signed: success", ss[0], ".4f")
r.kv("A with every decision signed: E[time]", ss[1], ".2f", "s")
r.line()
# enumerate all simple routes on a small graph; count decisions per route
edges = {"S": {"a": 20, "b": 30}, "a": {"c": 25, "d": 40, "S": 20}, "b": {"d": 20, "S": 30},
         "c": {"E": 30, "a": 25}, "d": {"E": 25, "a": 40, "b": 20}, "E": {}}
k_at = {n: len(e) for n, e in edges.items()}
paths = []


def dfs(node, path, dist):
    if node == "E":
        paths.append((dist, path[:]))
        return
    for nx, d in edges[node].items():
        if nx not in path:
            path.append(nx)
            dfs(nx, path, dist + d)
            path.pop()


dfs("S", ["S"], 0)
r.line("all simple routes S -> E on the toy graph:")
r.line("route         dist  decisions  success   E[time] s")
rows = []
for dist, p in sorted(paths):
    nodes = [(k_at[n] if n != "S" else k_at[n], False) for n in p[:-1] if k_at[n] > 1]
    succ, t, sp = m.route_stats(dist, nodes, cb, sf, v, det)
    rows.append((dist, "-".join(p), len(nodes), succ, t))
for dist, name, nd, succ, t in rows:
    r.line(f"{name:<12} {dist:5.0f} {nd:9d} {succ:9.4f} {t:10.2f}")
short = min(rows)
best = min(rows, key=lambda x: x[4])
r.kv("shortest route", short[1])
r.kv("fastest expected route", best[1])
c.publish(way_A_success=sa[0], way_B_success=sb[0], way_A_time=sa[1], way_B_time=sb[1])
r.save(c.out("l_way"))
