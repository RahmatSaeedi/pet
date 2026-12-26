r"""Chapter 66, one crew and two broken machines: which repair first?  Cyclotron line (Chapter 5, A-093) and transport
(A-1301).  Exact steady states; the crew may or may not leave a repair it has started.  Raw strings only."""
import itertools
import math

import numpy as np

import common as c
import model as m

MAIN = __name__ == "__main__"
CH = c.CH
YD = 365.25


def both_up(lams, mus, order, preempt=True, need=None):
    """P(all units of `need` up), one crew.  State = (failed set, unit in repair)."""
    n = len(lams)
    need = range(n) if need is None else need
    if preempt:
        return m.avail_of(m.steady(m.chain_generator(lams, mus, 1, order)), need)
    states = [(frozenset(), None)]
    for k in range(1, n + 1):
        for s in itertools.combinations(range(n), k):
            states += [(frozenset(s), j) for j in s]
    ix = {s: i for i, s in enumerate(states)}
    Q = np.zeros((len(states),) * 2)
    for (s, j), i in ix.items():
        for u in range(n):
            if u not in s:
                Q[i, ix[(s | {u}, u if j is None else j)]] += lams[u]
        if j is not None:
            rest = s - {j}
            nxt = next((u for u in order if u in rest), None)
            Q[i, ix[(rest, nxt)]] += mus[j]
    for i in range(len(states)):
        Q[i, i] = -Q[i].sum()
    pi = m.steady(Q)
    return float(sum(pi[ix[s]] for s in states if not (s[0] & set(need))))


C = (c.CY_MTBF, float(c.CY_MTTR[1]))
T = (CH["transport"]["mtbf_d"], CH["transport"]["mttr_d"])
R = (CH["reactor"]["mtbf_d"], CH["reactor"]["mttr_d"])
S = (CH["synthesis"]["mtbf_d"], CH["synthesis"]["mttr_d"])


def lm(units):
    return [1 / u[0] for u in units], [1 / u[1] for u in units]


def table(units, need):
    l, mu = lm(units)
    n = len(units)
    longf = sorted(range(n), key=lambda i: -units[i][1])
    shortf = longf[::-1]
    ind = math.prod(units[i][0] / sum(units[i]) for i in need)
    return {"two crews": ind, "long, may leave": both_up(l, mu, longf, True, need), "short, may leave": both_up(l, mu, shortf, True, need),
            "long, stays": both_up(l, mu, longf, False, need), "short, stays": both_up(l, mu, shortf, False, need)}


r = c.Rep()
r.line("FDG line = cyclotron line (40 d, 1.2 d) and transport (20 d, 0.2 d)")
TWO = table([C, T], [0, 1])
FOUR = table([R, C, S, T], [1, 3])
for nm, d in (("these two only", TWO), ("reactor and synthesis share the crew", FOUR)):
    r.line("")
    r.line(nm)
    for k, v in d.items():
        r.line(f"  {k:18s} P(line up) {v:.5f}   days lost a year {YD * (1 - v):6.2f}")
OPT = [both_up(*lm([R, C, S, T]), o, True, [1, 3]) for o in itertools.permutations(range(4))]
r.kv("best of the 24 orders, may leave", max(OPT), ".5f")
r.kv("worst of the 24 orders", min(OPT), ".5f")
FIRM = {}
if MAIN:
    rng = np.random.default_rng(6611)
    r.line("")
    r.line("Every mean time varied; order fixed by the VARIED repair times; 2000 cases")
    for w in (0.10, 0.25, 0.50):
        a = b = g = h = 0
        for _ in range(2000):
            U = [(x[0] * (1 + w * (2 * rng.random() - 1)), x[1] * (1 + w * (2 * rng.random() - 1))) for x in (R, C, S, T)]
            q = table(U, [1, 3])
            gain = q["two crews"] - q["long, may leave"]
            a += q["short, may leave"] > q["long, may leave"]
            g += (q["short, may leave"] - q["long, may leave"]) > 0.5 * gain
            b += q["short, stays"] > q["long, stays"]
            h += (q["short, stays"] - q["long, stays"]) > 0.5 * (q["two crews"] - q["long, stays"])
        FIRM[w] = [x / 2000 for x in (a, g, b, h)]
        r.line(f"+-{100 * w:.0f} %: short first better {a / 2000:.3f}; it closes over half the gap {g / 2000:.3f}; "[:76])
        r.line(f"      crew stays: short better {b / 2000:.3f}; closes over half the gap {h / 2000:.3f}")
    r.save(c.out("l_order"))
