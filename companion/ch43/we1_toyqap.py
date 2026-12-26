"""WE 43-1 (N): a toy quadratic assignment. Four units (F, T, L, W) on a 2x2
grid with the gates of A-840 moved to (-1,0) and (2,1). All 4! = 24 assignments
by hand-sized enumeration. Output: expected/we1_toyqap.txt"""
import itertools
import common as c
from common import Report, m
from l_e2_adjacency import affinity


def main():
    names = c.m.nodes()
    M = affinity()
    ix = {n: k for k, n in enumerate(names)}
    units = ["F", "T", "L", "W"]
    slots = [(0, 0), (0, 1), (1, 0), (1, 1)]
    gate = {"G1": (-1, 0), "G2": (2, 1)}
    pairs = []
    for a, b in itertools.combinations(units + ["G1", "G2"], 2):
        w = M[ix[a], ix[b]]
        if w > 0:
            pairs.append((a, b, w))
    r = Report()
    r.line("weighted trips per day between the toy nodes (affinity matrix)")
    r.table(["pair", "w"], [[a + "-" + b, w] for a, b, w in pairs], ["", ".2f"])
    r.line()
    # [start: solve]
    res = []
    for perm in itertools.permutations(range(4)):
        pos = {u: slots[perm[k]] for k, u in enumerate(units)}
        pos.update(gate)
        j = sum(w * (abs(pos[a][0] - pos[b][0]) + abs(pos[a][1] - pos[b][1]))
                for a, b, w in pairs)
        res.append((j, perm))
    res.sort()
    # [end: solve]
    rows = []
    for j, perm in res[:6]:
        grid = [["."] * 2 for _ in range(2)]
        for k, u in enumerate(units):
            s = slots[perm[k]]
            grid[s[0]][s[1]] = u
        rows.append([j, "".join(grid[0]) + "/" + "".join(grid[1])])
    r.line("six cheapest of the 24 assignments (rows north to south)")
    r.table(["J", "layout"], rows, [".2f", ""])
    r.kv("worst of the 24", res[-1][0], ".2f")
    r.kv("mean of the 24", sum(x[0] for x in res) / 24, ".2f")
    r.kv("best / mean", res[0][0] / (sum(x[0] for x in res) / 24), ".3f")
    r.line()
    r.line("sensitivity: scale one pair weight, re-run all 24")

    def best(pp):
        out = []
        for perm in itertools.permutations(range(4)):
            pos = {u: slots[perm[k]] for k, u in enumerate(units)}
            pos.update(gate)
            j = sum(w * (abs(pos[a][0] - pos[b][0]) + abs(pos[a][1] - pos[b][1])) for a, b, w in pp)
            out.append((j, perm))
        out.sort()
        j, perm = out[0]
        grid = [["."] * 2 for _ in range(2)]
        for k, u in enumerate(units):
            sl = slots[perm[k]]
            grid[sl[0]][sl[1]] = u
        return j, "".join(grid[0]) + "/" + "".join(grid[1])

    rows = []
    for pair, k in (("T-G1", 0.5), ("T-G1", 2.0), ("F-L", 0.5), ("F-L", 2.0), ("F-T", 0.25)):
        pp = [(a, b, w * (k if a + "-" + b == pair else 1.0)) for a, b, w in pairs]
        j, lay = best(pp)
        rows.append([pair, k, j, lay])
    r.table(["pair", "x", "min J", "best layout"], rows, ["", ".2f", ".2f", ""])
    r.save(c.OUT + "we1_toyqap.txt")


if __name__ == "__main__":
    main()
