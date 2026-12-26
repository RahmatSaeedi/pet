"""DS-VII: layout and streets together. For a layout, the lowest crossing score N_x over ALL
choices of equally short streets, exact (every choice counted, no search and no solver).

Why it is exact: a flow counts only through the set of street segments it uses, and a smaller
set never scores more, so for each flow only the inclusion-minimal sets are kept. Conflicts of
Chapter 43 tie people, material and maintenance only to waste, product and patients; so for
every (waste, product, patients) the other three are chosen each on its own.

Second part: the price of the zoning rule when the streets are chosen flow by flow, for all 720
orders of the flows (every one of the 362,880 layouts scored for each order).

Not in run_all: run it by hand (about 1 minute for the first part, 10 for the second on 10
processors). Output: expected/ds7_streets.json (read by ds7_lib.best_streets)
and expected/ds7_streets.txt."""
import itertools
import json
import os
import sys
import time

import numpy as np

import ds7_lib as d

HUB = ("waste", "product", "patients")
FREE = ("people", "material", "maintenance")


def setup():
    L = d.layouts() if "lay" in d._CACHE else None
    fc = L["fc"] if L else d.load(43, "fullcount")
    m = L["m"] if L else d.load(43, "model")
    K, ko = m.conflict_K()
    k = {(a, b): K[ko.index(a), ko.index(b)] for a in ko for b in ko}
    assert all(k[a, b] == 0 for a in FREE for b in FREE)
    return m, fc.path_table()[0], fc.POP.astype(float), k


def minimal(masks):
    """Inclusion-minimal members of a set of bit masks."""
    out = []
    for x in sorted(masks, key=lambda v: bin(v).count("1")):
        if not any(x & y == y for y in out):
            out.append(x)
    return out


def unions(perm, S):
    """For each flow, the minimal street sets its trips can use together."""
    m, tab, _, _ = S
    at = [int(v) for v in perm] + [9, 10]
    out = {}
    for f in m.FLOWS:
        cur = [0]
        for ff, i, j, _ in m.flow_pairs():
            if ff == f:
                cur = minimal({u | p for u in cur for p in tab[at[i], at[j]]})
        out[f] = np.array(cur, dtype=np.int64)
    return out


def fewest(perm, S) -> float:
    _, _, pop, k = S
    U = unions(perm, S)
    w, p = (x.ravel() for x in np.meshgrid(U["waste"], U["product"]))
    base = k["waste", "product"] * pop[w & p]
    best = np.inf
    for a in U["patients"]:
        t = base + k["waste", "patients"] * pop[w & a] + k["product", "patients"] * pop[p & a]
        for f in FREE:
            u = U[f][:, None]
            t = t + (k[f, "waste"] * pop[u & w] + k[f, "product"] * pop[u & p] + k[f, "patients"] * pop[u & a]).min(0)
        best = min(best, float(t.min()))
    return best


_S = None


def _one(perm):
    global _S
    _S = _S or setup()
    return fewest(perm, _S)


def _pool():
    from concurrent.futures import ProcessPoolExecutor     # here: only the hand runs need it
    return ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 3))


def run(perms):
    with _pool() as ex:
        return list(ex.map(_one, [tuple(int(v) for v in p) for p in perms], chunksize=16))


def _order_price(o):
    """Zoning price at the example q for one order in which the flows choose their streets."""
    L = d.layouts()
    m, q = L["m"], d.R("ds7.layout_price")["q_example"]
    keep = m.FLOWS
    m.FLOWS = list(o)
    try:
        t = L["J"] + q * L["fc"].scores(L["perms"])
    finally:
        m.FLOWS = keep
    return float(t[L["z"]].min() / t.min() - 1)


def order_prices():
    m = d.layouts()["m"]
    with _pool() as ex:
        return list(ex.map(_order_price, itertools.permutations(m.FLOWS)))


def main():
    r = d.Report()
    L = d.layouts()
    P, J, N = d.zoned()
    t0 = time.time()
    A = np.array(run(L["perms"]))                    # all 362,880 layouts
    print(f"{len(A)} layouts, {time.time() - t0:.0f} s", file=sys.stderr)
    assert (A <= L["N"]).all()                       # never above the flow-by-flow rule
    B = A[L["z"]]
    b = fewest(L["B"], setup())
    qs = list(range(0, 41))
    price = [float((J + q * B).min() / (L["J"] + q * A).min() - 1) for q in qs]
    t0 = time.time()
    op = np.array(order_prices())
    print(f"720 orders, {time.time() - t0:.0f} s", file=sys.stderr)
    out = dict(order_prices=[round(float(x), 6) for x in op], note="lowest N_x over all equally short streets; zoned = the 864 layouts in the order of ds7_lib.zoned()",
               zoned=B.tolist(), designer=b, prices=qs, zoning_price=price)
    with open(os.path.join(d.HERE, "expected", "ds7_streets.json"), "w", encoding="utf-8", newline=d.NL) as fh:
        json.dump(out, fh)
    r.line(f"layouts solved: {len(A)}; designer's layout {b:.0f}; Z5 {B[d.price_steps(J, N)[-1][1]]:.0f}; cheapest zoned layout {B[J.argmin()]:.0f}")
    for nm, PP, JJ, NN in (("zoned", P, J, B), ("all", L["perms"], L["J"], A)):
        r.line(f"winner with the best streets, {nm}")
        r.table(["q from", "J", "N_x", "layout"], [[q, JJ[i], NN[i], d.name(PP[i])] for q, i in d.price_steps(JJ, NN)], [".2f", ".2f", ".0f", ""])
    r.line("price of the zoning rule, per cent: " + "  ".join(f"q={q}: {100 * price[q]:.1f}" for q in (0, 1, 3, 5, 7, 10, 15, 20, 30, 40)))
    r.line(f"  streets flow by flow, q = 10, {len(op)} orders: from {100 * op.min():.1f} to {100 * op.max():.1f}, median {100 * np.median(op):.1f}; order of Ch 43 {100 * op[0]:.1f}, below it {int((op < op[0] - 1e-9).sum())}")
    rel = d.relations(P)
    r.line("extra cost of a relation where the winner breaks it, and price of breaking it where it holds")
    for q in (0, 3, 5, 7, 10, 12, 15, 17, 20, 25, 30, 40):
        t = J + q * B
        r.line(f"  q={q:2d} {d.name(P[t.argmin()])}  " + "  ".join(
            f"{k} {'yes' if v[t.argmin()] else 'no '} {100 * abs(t[v].min() / t[~v].min() - 1):.1f}" for k, v in rel.items()))
    d.save("ds7_streets", r)


if __name__ == "__main__":
    main()
