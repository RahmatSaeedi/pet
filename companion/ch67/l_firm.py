r"""What of the puzzle stands when sizes and programmes vary: share of random programmes that leave a pair out.
Two ways to draw a room: k of v at random; or the campus always and k-1 of the rest at random."""
import json
import os

import numpy as np

import common as c
import model as m
from homayoun.report import ROOT

NS = 40000


def miss_share(v, k, n, fixed, rng, N=NS, block=10000):
    bad = tot = 0
    un = 0.0
    iu = np.triu_indices(v, 1)
    while tot < N:
        r = rng.random((block, n, v))
        if fixed:
            r[:, :, 0] = -1
        X = np.zeros((block, n, v), np.int32)
        np.put_along_axis(X, np.argsort(r, axis=2)[:, :, :k], 1, 2)
        M = np.einsum("nea,neb->nab", X, X)[:, iu[0], iu[1]]
        u = (M == 0).sum(1)
        bad += int((u > 0).sum())
        un += float(u.sum())
        tot += block
    return bad / tot, un / tot


if __name__ == "__main__":
    rng = np.random.default_rng(c.MC["seed"])
    J = {}
    r = c.Rep()
    r.line(f"share of random programmes that leave at least one pair out ({NS} programmes each)")
    rows = []
    for v in (6, 7, 8, 9):
        for k in (3, 4, 5):
            f, u = miss_share(v, k, 10, False, rng)
            g, w = miss_share(v, k, 10, True, rng)
            mn = len(m.min_cover_all(v, k))
            b1, b2 = m.cover_bounds(v, k)
            rows.append([v, k, mn, b1, b2, f, g])
            J[f"{v},{k}"] = [mn, f, g, u, w, b1, b2]
    r.table(["orgs", "room", "fewest", "pair bound", "seat bound", "ten, random", "ten, campus always"], rows,
            ["d", "d", "d", "d", "d", ".3f", ".3f"])
    r.line()
    r.line("seven organisations, rooms of four, number of exercises n")
    rows = []
    for n in (5, 7, 10, 15, 20, 30):
        f, _ = miss_share(7, 4, n, False, rng)
        g, _ = miss_share(7, 4, n, True, rng)
        rows.append([n, f, g])
        J[f"n{n}"] = [f, g]
    r.table(["n", "random", "campus always"], rows, ["d", ".3f", ".3f"])
    r.kv("largest standard error", 0.5 / NS ** 0.5, ".4f")
    r.kv("one given pair, n = 10, random: (5/7)^10", (5 / 7) ** 10, ".4f")
    r.kv("21 pairs, mean number left out", 21 * (5 / 7) ** 10, ".3f")
    r.save(c.out("l_firm"))
    json.dump(J, open(os.path.join(ROOT, "companion", "ch67", "expected", "firm.json"), "w", encoding="utf-8", newline="\n"), indent=1)
