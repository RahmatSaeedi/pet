r"""Lessons e-cover and f-joint: what was practised, counted by duty; plans that hold when somebody is absent."""
import numpy as np

import common as c
import l_puzzle as z
import model as m


def absent(plan, q, rng, N=40000):
    X = np.zeros((len(plan), 7), np.int32)
    for i, g in enumerate(plan):
        X[i, list(g)] = 1
    Y = X[None] * (rng.random((N, len(plan), 7)) > q)
    iu = np.triu_indices(7, 1)
    u = (np.einsum("nea,neb->nab", Y, Y)[:, iu[0], iu[1]] == 0).sum(1)
    return (u > 0).mean(), u.mean()


def missed(plan, q):
    """Mean pairs of 21 that never meet: sum over pairs of (1-(1-q)^2)^(times invited together)."""
    s = 1 - (1 - q) ** 2
    return sum(s ** k for k in m.meetings(7, plan).values())


def crossing(p1, p2, lo, hi):
    f = lambda q: missed(p1, q) - missed(p2, q)
    assert f(lo) * f(hi) < 0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(lo) * f(mid) > 0 else (lo, mid)
    return lo


def better_ten(rng, tries=60, steps=3000):
    """Planned ten rooms of four, no organisation fixed: local search for few missed pairs at q = 0.1 (an upper bound)."""
    import itertools
    G = list(itertools.combinations(range(7), 4))
    best = None
    for _ in range(tries):
        P = [G[i] for i in rng.integers(35, size=10)]
        v = missed(P, .1)
        for _ in range(steps // 50):
            old = v
            for i in range(10):
                w, g = min((missed(P[:i] + [g] + P[i + 1:], .1), g) for g in G)
                if w < v - 1e-12:
                    P[i], v = g, w
            if v == old:
                break
        if best is None or v < best[0] - 1e-12:
            best = (v, P)
    return best


if __name__ == "__main__":
    r = c.Rep()
    V = c.CV
    cnt = m.coverage_counts(10, V["drill_functions"], V["per_year"], V["years"])
    r.line(f"{sum(V['per_year']) * V['years']} exercises in {V['years']} years; times each duty was practised:")
    r.table(["duty", "times"], [[a, b] for a, b in zip(V["functions"], cnt)], ["", "d"])
    r.save(c.out("l_cover"))

    r = c.Rep()
    rng = np.random.default_rng(c.MC["seed"])
    r.line("each invited organisation is absent with probability q, independently; pairs of 21 that did not meet")
    rows = []
    ten = z.ROOMS
    for q in (0.0, 0.05, 0.10, 0.20):
        a, b = absent(z.FIVE, q, rng), absent(z.SEVEN, q, rng)
        d = absent(ten, q, rng)
        rows.append([q, a[1], b[1], d[1], a[0], b[0], d[0]])
    r.table(["q", "five", "seven", "ten held", "P five", "P seven", "P ten"], rows, [".2f"] + [".2f"] * 3 + [".3f"] * 3)
    r.line("seats: five " + str(5 * 4) + ", seven " + str(7 * 4) + ", ten " + str(10 * 4))
    r.line("exact means at q = 0.10: " + ", ".join(f"{n} {missed(p, .1):.3f}" for n, p in (("five", z.FIVE), ("seven", z.SEVEN), ("ten held", ten), ("ten with the campus always", z.TEN))))
    v, P = better_ten(rng, 12)
    r.line(f"a planned ten without a fixed organisation: {v:.3f} at q = 0.10, times together {sorted(m.meetings(7, P).values())}")
    r.line(f"  plan {sorted(P)}")
    r.line(f"turning points in q: five against ten held {crossing(z.FIVE, ten, .001, .2):.4f}, seven against ten held {crossing(z.SEVEN, ten, .1, .5):.4f}")
    r.save(c.out("l_joint"))
