r"""Worked examples of Chapter 67."""
import itertools
import math

import common as c
import model as m

if __name__ == "__main__":
    r = c.Rep()
    for name, rows in (("draft", c.MX["raci"]), ("repaired", c.MX_FIXED)):
        bad, _ = m.raci_check(rows)
        imp = m.implied_pairs(rows)
        r.line(f"{name}: rows without exactly one A {[(i + 1, k) for i, k in bad]}; pairs {len(imp)}; row 7 {m.implied_pairs([rows[6]])}; row 8 {m.implied_pairs([rows[7]])}")
    r.save(c.out("we1"))

    # two numbers x, y of change 17; requirements as functions; (a) P2 y >= 25, (b) y >= 35
    r = c.Rep()
    g = [(x / 2, y / 2) for x in range(0, 141) for y in range(0, 141)]
    for lim in (25, 35):
        S = {"S1 x>=20": lambda x, y: x >= 20, "S2 y>=10": lambda x, y: y >= 10, "S3 x+y<=50": lambda x, y: x + y <= 50}
        P = {"P1 x<=30": lambda x, y: x <= 30, f"P2 y>={lim}": lambda x, y, k=lim: y >= k}
        for (a, f), (b, h) in itertools.product(S.items(), P.items()):
            r.line(f"{a} with {b}: {'agree' if any(f(x, y) and h(x, y) for x, y in g) else 'NO'}")
        al = [p for p in g if all(f(*p) for f in list(S.values()) + list(P.values()))]
        r.line(f"all five, P2 {lim}: {len(al)} grid points" + (f", x {min(x for x, _ in al)} to {max(x for x, _ in al)}, y {min(y for _, y in al)} to {max(y for _, y in al)}" if al else ""))
    r.save(c.out("we2"))

    r = c.Rep()
    G = c.GR
    e, mu, act = m.allocate(G["we3_w"], G["we3_n"], G["we3_tau"], G["we3_E"])
    r.line(f"ln mu {math.log(mu):.3f}, work {[round(x, 1) for x in e]}, total {sum(a * b for a, b in zip(e, G['we3_n'])):.1f}")
    eq = m.uniform_alloc(G["we3_n"], G["we3_E"])
    r.line(f"left {m.exposure(G['we3_w'], G['we3_n'], G['we3_tau'], e):.1f}; equal {eq[0]:g} each, left {m.exposure(G['we3_w'], G['we3_n'], G['we3_tau'], eq):.0f}; "
           f"mu x items {mu * sum(G['we3_n']):.1f}")
    sw = [x for x in G["we3_w"]]
    ew = m.allocate([500.0, 60.0, 1.0], G["we3_n"], G["we3_tau"], G["we3_E"])[0]
    r.line(f"second weight taken 3 times too large: work {[round(x, 1) for x in ew]}, left {m.exposure(sw, G['we3_n'], G['we3_tau'], ew):.1f}")
    r.save(c.out("we3"))

    r = c.Rep()
    for p, q in ((4, 9), (6, 9), (4, 10), (4, 8)):
        res = {}
        for o in range(q):
            t = [x for x in range(p * q) if x % p == 0 and (x - o) % q == 0]
            res[o] = len(t) * math.gcd(p, q) and t[:1]
        r.line(f"periods {p}, {q}: common factor {math.gcd(p, q)}, starts of the second that keep them apart {[o for o in res if not res[o]]}")
    r.line("4 and 9, starts 0 and 1: together in quarter index " + str([t for t in range(36) if t % 4 == 0 and (t - 1) % 9 == 0]))
    r.save(c.out("we4"))

    r = c.Rep()
    g8 = m.min_cover_all(8, 4)
    couples = [(0, 1), (2, 3), (4, 5), (6, 7)]
    plan = [a + b for a, b in itertools.combinations(couples, 2)]
    M = m.meetings(8, plan)
    r.line(f"eight organisations: bounds {m.cover_bounds(8, 4)}, exact {len(g8)}; plan from couples {plan}, met: once {sum(x == 1 for x in M.values())}, three times {sum(x == 3 for x in M.values())}, never {sum(x == 0 for x in M.values())}")
    r.save(c.out("we5"))
