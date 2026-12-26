r"""Lessons g-count and g-icd: how many interfaces N packages create, what they cost, and how a
network of interface-control documents spreads a change (A-1232, A-1233).  Raw strings only.
Run from the project root:  python -X utf8 companion/ch62/l_interface.py"""
import itertools
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
IF, IC = c.IF, c.IC
rho, e_pd, p_def, k_c = (IF["density"], IF["effort_pd_per_interface"], IF["p_defect_per_interface"],
                         IF["coordination_pd_per_pair_group"])

# ---------------------------------------------------------------------- g-count
r = Report()
r.line("How many interfaces do N packages create? (A-1232)")
# [start: count]
def pairs(N):
    return N * (N - 1) // 2
def pairs_by_listing(N):
    return sum(1 for _ in itertools.combinations(range(N), 2))
# [end: count]
for N in (4, 8, 12):
    assert pairs(N) == pairs_by_listing(N)
rows = []
for N in IF["N_grid"]:
    Mp = pairs(N)
    Ma = rho * Mp
    rows.append([N, Mp, Ma, e_pd * Ma, p_def * Ma, 1 - (1 - p_def) ** Ma])
r.table(["N", "pairs", "active", "effort pd", "E[defects]", "P(>=1 defect)"], rows,
        [".0f", ".0f", ".1f", ".1f", ".3f", ".4f"])
r.line(f"  active = density {rho} x pairs; {e_pd:.0f} person-days each; p = {p_def}")
r.line()
r.line("Growth: the ratio of pairs when N doubles, and the ratio of N(N-1)/2 to N")
rows = []
for N in (4, 8, 16):
    rows.append([N, 2 * N, pairs(2 * N) / pairs(N), pairs(N) / N])
r.table(["N", "2N", "pairs(2N)/pairs(N)", "pairs/N"], rows, [".0f", ".0f", ".3f", ".2f"])
r.line()
r.line("Grouping 24 packages into G groups with one lead each (A-1232)")
N = 24
# [start: groups]
def group_pairs(N, G):
    g = N / G
    return G * g * (g - 1) / 2 + G * (G - 1) / 2
G_star = (N * N / 2.0) ** (1.0 / 3.0)
# [end: groups]
rows = []
for G in (1, 2, 3, 4, 6, 8, 12, 24):
    inside = G * (N / G) * (N / G - 1) / 2
    between = G * (G - 1) / 2
    rows.append([G, N // G, inside, between, inside + between, e_pd * rho * inside + k_c * between])
r.table(["G", "size g", "inside", "between", "total", "effort pd"], rows,
        [".0f", ".0f", ".0f", ".0f", ".0f", ".1f"])
r.kv("continuous optimum G* = (N^2/2)^(1/3)", G_star, ".4f")
G_exact = m.solve_bisect(lambda G: -N * N / (2 * G * G) + G - 0.5, 1.0, 30.0)
r.kv("exact stationary point, G^3 - G^2/2 = N^2/2", G_exact, ".4f")
r.kv("count at the exact stationary point (continuous G)", group_pairs(N, G_exact), ".2f")
r.kv("count at the cube-root approximation (continuous G)", group_pairs(N, G_star), ".2f")
cands = [G for G in range(1, N + 1) if N % G == 0]
Gbest = min(cands, key=lambda G: group_pairs(N, G))
r.kv("best divisor of 24 by the count", Gbest)
r.kv("count at the best divisor", group_pairs(N, Gbest), ".0f")
r.kv("count with no grouping (G = 1)", group_pairs(N, 1), ".0f")
r.kv("reduction", 1 - group_pairs(N, Gbest) / group_pairs(N, 1), ".4f")
r.kv("star around one integrator: interfaces", N - 1, ".0f")
r.line()
r.line("The optimum for other N")
rows = []
for NN in (8, 24, 64, 216, 1000):
    Gs = (NN * NN / 2.0) ** (1.0 / 3.0)
    rows.append([NN, Gs, NN / Gs, group_pairs(NN, Gs), pairs(NN)])
r.table(["N", "G*", "N/G*", "count at G*", "pairs N(N-1)/2"], rows, [".0f", ".3f", ".3f", ".1f", ".0f"])
if MAIN:
    r.save(c.out("l_count"))
c.publish(pairs_8=pairs(8), pairs_24=pairs(24), G_star_24=G_star, group_best_24=group_pairs(N, Gbest))

# ---------------------------------------------------------------------- g-icd
r = Report()
nodes, edges = IC["nodes"], [tuple(e) for e in IC["edges"]]
r.line("A fictional interface network of 8 packages (A-1233)")
# [start: deg]
deg = {n: 0 for n in nodes}
for a, b in edges:
    deg[a] += 1
    deg[b] += 1
# [end: deg]
Nn = len(nodes)
r.kv("packages", Nn)
r.kv("interfaces (ICDs)", len(edges))
r.kv("possible pairs N(N-1)/2", pairs(Nn))
r.kv("density of the network", len(edges) / pairs(Nn), ".4f")
r.kv("sum of degrees", sum(deg.values()))
r.kv("twice the number of edges", 2 * len(edges))
r.line()
rows = sorted(([n, deg[n]] for n in nodes), key=lambda x: -x[1])
r.table(["package", "degree"], rows, ["", ".0f"])
chg = IC["changes_per_package_year"]
# an ICD is revised whenever EITHER of its two packages changes
rate_icd = 2 * chg
r.kv("changes per package per year", chg, ".2f")
r.kv("revision rate of one ICD (either end)", rate_icd, ".2f", "per year")
r.kv("ICD revisions per year, whole network", rate_icd * len(edges), ".1f")
sign = {n: rate_icd * deg[n] for n in nodes}
rows = sorted(([n, deg[n], sign[n]] for n in nodes), key=lambda x: -x[1])
r.line()
r.table(["package", "degree", "sign-offs per year"], rows, ["", ".0f", ".1f"])
r.kv("sum of the sign-offs (each ICD has two signatures)", sum(sign.values()), ".1f")
r.line()
# removing the hub
hub = max(nodes, key=lambda n: deg[n])
e2 = [e for e in edges if hub not in e]
r.kv("hub (most interfaces)", hub)
r.kv("interfaces without the hub", len(e2))
r.kv("share of all interfaces the hub signs", deg[hub] / len(edges), ".4f")
# a change in the hub: which packages are one step away
r.kv("packages one step from the hub", deg[hub])
# two-step reach of every node
adj = {n: set() for n in nodes}
for a, b in edges:
    adj[a].add(b)
    adj[b].add(a)
rows = []
for n in nodes:
    one = adj[n]
    two = set()
    for x in one:
        two |= adj[x]
    two -= one
    two.discard(n)
    rows.append([n, len(one), len(two), len(one) + len(two)])
r.line()
r.table(["package", "1 step", "2 steps", "reach"], rows, ["", ".0f", ".0f", ".0f"])
r.line()
# [start: star]
star = Nn - 1
mesh = pairs(Nn)
# [end: star]
r.kv("mesh: every pair", mesh)
r.kv("star around one integrator", star)
r.kv("this network", len(edges))
r.kv("integrator's own interfaces in the star", star)
r.kv("integrator's interfaces here (hub degree)", deg[hub])
if MAIN:
    r.save(c.out("l_icd"))
c.publish(icd_edges=len(edges), icd_density=len(edges) / pairs(Nn), icd_revisions=rate_icd * len(edges),
          icd_hub_deg=deg[hub])
