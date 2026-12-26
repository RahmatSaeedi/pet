r"""Chapter 66: one budget, seven items (A-1306): the rule "largest reduction per price" against the exact best stock
(dynamic programming over the money).  Raw strings only."""
import numpy as np

import common as c
import model as m

MAIN = __name__ == "__main__"
IT = c.SP["items"]
NM = [x[0] for x in IT]
MU = [n * lam * L for _, n, lam, L, _, _ in IT]
PR = [int(round(2 * x[4])) for x in IT]          # half units: every price an integer
B0 = int(round(2 * c.SP["price_budget"]))
SMAX = 14


def dp(mus, prices, budget, smax=SMAX):
    """least total expected shortage with total price <= budget, and the stock that gives it"""
    val = np.zeros(budget + 1)
    pick = []
    for mu, p in zip(mus, prices):
        e = [m.ebo(s, mu) for s in range(smax + 1)]
        new, ch = np.full(budget + 1, np.inf), np.zeros(budget + 1, int)
        for s in range(smax + 1):
            if s * p > budget:
                break
            cand = np.full(budget + 1, np.inf)
            cand[s * p:] = val[: budget + 1 - s * p] + e[s]
            b = cand < new - 1e-15
            new[b], ch[b] = cand[b], s
        val = new
        pick.append(ch)
    S, b = [], budget
    for ch, p in zip(reversed(pick), reversed(prices)):
        S.append(int(ch[b]))
        b -= S[-1] * p
    return S[::-1], float(val[budget])


def tot(S):
    return sum(m.ebo(s, mu) for s, mu in zip(S, MU))


r = c.Rep()
r.line("Expected units short without any spare (mu) and the first steps of the rule")
for nm, mu, p in zip(NM, MU, PR):
    r.line(f"  {nm:18s} mu {mu:.3f}  price {p / 2:5.1f}  e(0..4) " + " ".join(f"{m.ebo(s, mu):.4f}" for s in range(5)) + f"  first step per price {(m.ebo(0, mu) - m.ebo(1, mu)) / (p / 2):.4f}")
r.line("")
TAB = {}
for b in (50, 100, 150, 200, 250, 300, 400, 500):
    Sg, sp = m.greedy_stock(MU, PR, 2 * b)
    Sb, vb = dp(MU, PR, 2 * b)
    TAB[b] = (Sg, sp / 2, tot(Sg), Sb, vb)
    r.line(f"money {b}: rule {Sg} spends {sp / 2:.0f}, short {tot(Sg):.4f};  best {Sb} short {vb:.4f}")
eq = [2, 2, 2, 2, 2, 2, 2]
r.line(f"two of each: price {sum(2 * p for p in PR) / 2:.0f}, short {tot(eq):.4f}")
even = [int((2 * 200 / 7) // p) for p in PR]
r.line(f"200 units of money shared equally between the seven: {even} short {tot(even):.4f}")
cheap = TAB[200]
if MAIN:
    rng = np.random.default_rng(6615)
    r.line("")
    r.line("300 varied cases, money 100 to 500: the rule against the best and against class targets at the same money")
    for w in (0.10, 0.25, 0.50):
        same, gap, ahead = 0, [], 0
        for _ in range(300):
            mu = [x * (1 + w * (2 * rng.random() - 1)) for x in MU]
            pr = [max(1, int(round(x * (1 + w * (2 * rng.random() - 1))))) for x in PR]
            b = int(rng.integers(200, 1001))
            Sg, sp = m.greedy_stock(mu, pr, b)
            vg = sum(m.ebo(s, x) for s, x in zip(Sg, mu))
            vb = dp(mu, pr, b)[1]
            same += vg <= vb * (1 + 1e-9)
            gap.append(vg / vb - 1)
            ev = [int((b / 7) // p) for p in pr]
            ahead += vg < sum(m.ebo(s, x) for s, x in zip(ev, mu))
        r.line(f"+-{100 * w:.0f} %: exactly the best {same / 300:.3f}; median excess {100 * np.median(gap):.1f} %, 95 % {100 * np.percentile(gap, 95):.0f} %; better than equal shares of the money {ahead / 300:.3f}")
    r.save(c.out("l_best"))
