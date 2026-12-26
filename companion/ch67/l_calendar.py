r"""Lesson e-calendar: duties with different periods, the quarter in which all fall together, and the common factor."""
import itertools
import math

import common as c
import model as m

if __name__ == "__main__":
    r = c.Rep()
    P, E = c.CL["period_q"], c.CL["effort"]
    H = m.lcm_all(P)
    a = m.loads(P, E, [0] * 6, H)
    off, ld = m.level_offsets(P, E)
    r.line(f"periods {P} quarters, work {E}, cycle {H} quarters")
    r.kv("mean work a quarter", sum(e / p for p, e in zip(P, E)), ".2f")
    r.kv("largest, all started together", max(a))
    r.line(f"best starts {off}: largest {max(ld)}")
    r.line("first 20 quarters together: " + " ".join(f"{x:g}" for x in a[:20]))
    r.line("first 20 quarters shifted:  " + " ".join(f"{x:g}" for x in ld[:20]))
    r.kv("quarters of the cycle at the largest value, together", sum(x == max(a) for x in a))
    r.line("common factors: " + str({(x, y): math.gcd(x, y) for x, y in itertools.combinations(P[1:], 2)}))
    # theorem by brute force: can two duties be kept apart iff gcd > 1
    ok = all((all(any((t - o1) % p == 0 and (t - o2) % q == 0 for t in range(p * q)) for o1 in range(p) for o2 in range(q)))
             == (math.gcd(p, q) == 1) for p in range(2, 13) for q in range(2, 13))
    r.line(f"periods 2 to 12, all starts: always together some time if and only if the common factor is 1: {ok}")
    # audit every 5 years becomes 19 or 21 quarters
    for q20 in (19, 20, 21):
        P2 = [1, 4, 6, 8, 12, q20]
        r.line(f"audit every {q20} quarters: kept apart from 4, 6, 8, 12? {[math.gcd(q20, x) > 1 for x in P2[1:5]]}")
    r.save(c.out("l_calendar"))
