"""Lesson sec-ch43-f3-trade: travel cost J against crossing score N_x (greedy
routing) over ALL 362 880 assignments. Pareto front, correlation, price of
separation. Output: expected/l_f3_pareto.txt"""
import csv
import os

import numpy as np

import common as c
import fullcount
from common import Report, m
from l_c1_overlay import adjacency_violations


def main():
    r = Report()
    perms, tot = m.all_costs()
    N = fullcount.scores(perms)
    rng = np.random.default_rng(43)
    for i in rng.choice(len(tot), 200, replace=False):
        assert m.crossing_counts(m.route_all(tuple(int(x) for x in perms[i])))[0] == N[i]
    # [start: solve]
    front, best = [], np.inf
    for i in np.lexsort((N, tot)):       # cheapest first
        if N[i] < best:                  # lower score than every cheaper layout
            best = N[i]
            front.append(int(i))
    # [end: solve]
    r.kv("assignments evaluated", len(tot), "d", "(200 rechecked with model.route_all)")
    r.kv("correlation J, Nx", float(np.corrcoef(tot, N)[0, 1]), ".3f")
    r.kv("Nx: min / median / max", f"{N.min():.0f} / {np.median(N):.0f} / {N.max():.0f}")
    r.kv("layouts below the designer's in both numbers", int(((tot < 965.95) & (N < 54)).sum()), "d")
    r.line()
    r.line("Pareto front in (J, Nx), sorted by J; dJ/dN to the next score; lowest J + q N")
    rows = []
    for k, i in enumerate(front):
        p = tuple(int(x) for x in perms[i])
        step = (tot[i] - tot[front[k - 1]]) / (N[front[k - 1]] - N[i]) if k else None
        rows.append([tot[i], N[i], "" if step is None else f"{step:.2f}", len(adjacency_violations(p)),
                     " / ".join("".join(x) for x in m.grid_from_perm(p))])
    r.table(["J", "Nx", "price", "V", "layout"], rows, [".2f", ".0f", "", "d", ""])
    for q in (5.0, 10.0):
        k = min(front, key=lambda i: tot[i] + q * N[i])
        r.kv(f"lowest J + {q:.0f} N", f"{tot[k]:.1f} + {q:.0f} x {N[k]:.0f} = {tot[k] + q * N[k]:.1f}")
    won = sorted({min(front, key=lambda i: tot[i] + q * N[i]) for q in np.linspace(0, 60, 60001)}, key=lambda i: tot[i])
    r.kv("chosen by some price q", "  ".join(f"({tot[i]:.1f},{N[i]:.0f})" for i in won))
    r.save(c.OUT + "l_f3_pareto.txt")
    cells = {}
    show = rng.choice(len(tot), 1500, replace=False).tolist() + np.argsort(tot)[:1500].tolist()
    for i in show:
        cells[f"{tot[i]:.2f}", f"{N[i]:.0f}"] = 0
    for i in front:
        cells[f"{tot[i]:.2f}", f"{N[i]:.0f}"] = 1
    with open(os.path.join(c.ROOT, "diagrams", "data", "ch43-pareto.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["J", "Nx", "front"])
        for (a, b), k in sorted(cells.items(), key=lambda t: float(t[0][0])):
            w.writerow([a, b, k])


if __name__ == "__main__":
    main()
