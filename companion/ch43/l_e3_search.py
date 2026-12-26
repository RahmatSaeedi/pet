"""Lesson sec-ch43-e-search: exhaustive search of all 9! assignments, the cost
spread, a swap-descent from the construction order, a zoned optimum, and how
the optimum moves when each flow weight is halved or doubled.
Output: expected/l_e3_search.txt"""
import numpy as np
import common as c
from common import Report, m

LAY_A = [list("RCP"), list("FTW"), list("LMA")]
LAY_B = [list("ATF"), list("RPC"), list("WML")]


def zoned_mask(perms):
    """T and A in the north row; W, L, M in the south row (clinical north,
    service south). perms[:, u] = slot of unit u."""
    codes = c.m.reg("units")["codes"]
    row = perms // 3
    ix = {k: i for i, k in enumerate(codes)}
    return ((row[:, ix["T"]] == 0) & (row[:, ix["A"]] == 0) & (row[:, ix["W"]] == 2)
            & (row[:, ix["L"]] == 2) & (row[:, ix["M"]] == 2))


def main():
    r = Report()
    perms, tot = c.m.all_costs()
    # [start: solve]
    i0 = int(np.argmin(tot))
    mask = zoned_mask(perms)
    iz = int(np.argmin(np.where(mask, tot, np.inf)))
    pa = c.m.perm_from_grid(LAY_A)
    pb = c.m.perm_from_grid(LAY_B)
    pd, jd, steps = c.m.two_opt(pa)
    # [end: solve]
    r.kv("assignments searched", len(tot), "d")
    r.kv("min J", tot.min(), ".2f")
    r.kv("median J", float(np.median(tot)), ".2f")
    r.kv("max J", tot.max(), ".2f")
    r.kv("share of all assignments better than A", float((tot < c.m.travel_cost(pa)).mean()), ".4f")
    r.kv("share of all assignments better than B", float((tot < c.m.travel_cost(pb)).mean()), ".4f")
    r.line()
    fmt = lambda p: " / ".join("".join(x) for x in c.m.grid_from_perm(p))
    r.line("global optimum C: " + fmt(perms[i0]) + f"   J = {tot[i0]:.2f}")
    r.line("zoned optimum D : " + fmt(perms[iz]) + f"   J = {tot[iz]:.2f}")
    r.kv("zoned assignments", int(mask.sum()), "d")
    r.kv("price of the zoning rule D/C - 1", tot[iz] / tot[i0] - 1, ".4f")
    r.line()
    r.line("swap descent from A: " + fmt(pd) + f"   J = {jd:.2f}  in {steps} swaps")
    r.line()
    r.line("sensitivity: scale one flow weight, re-run the whole search")
    rows = []
    for f in c.m.FLOWS:
        for k in (0.5, 2.0):
            w = dict(c.m.weights())
            w[f] *= k
            p2, t2 = c.m.all_costs(w)
            j2 = int(np.argmin(t2))
            base_here = c.m.travel_cost(tuple(perms[i0]), w=w)
            rows.append([f, k, fmt(p2[j2]), base_here / t2[j2] - 1])
    r.table(["flow", "x", "optimum", "regret of C"], rows, ["", ".1f", "", ".4f"])
    r.line()
    rng = np.random.default_rng(43)
    finals = []
    for _ in range(100):
        p0 = tuple(int(x) for x in rng.permutation(9))
        finals.append(c.m.two_opt(p0)[1])
    finals = np.array(finals)
    r.line("swap descent from 100 random starts (seed 43)")
    r.kv("reached the global minimum", int((finals < tot.min() + 1e-6).sum()), "d", "of 100")
    r.kv("mean final J", finals.mean(), ".2f")
    r.kv("worst final J", finals.max(), ".2f")
    r.kv("worst final J above the minimum", finals.max() / tot.min() - 1, ".4f")
    r.save(c.OUT + "l_e3_search.txt")


if __name__ == "__main__":
    main()
