"""WE 36-6 (E): 1oo2 and 2oo3 unavailability with a common cause, by the
closed forms and by ENUMERATING the 2^n train states (a different route:
no algebra is shared). Output: expected/we6_ccf.txt"""
import itertools
import common as c
from common import Report, m


# [start: solve]
def enumerate_unavail(u1, beta, n, need_fail):
    """Function fails if >= need_fail trains are failed, or if the common
    cause (probability beta*u1) takes all trains out. Independent part has
    q = (1-beta) u1 per train; the two causes are added (rare-event)."""
    q = (1.0 - beta) * u1
    ind = 0.0
    for st in itertools.product([0, 1], repeat=n):
        if sum(st) >= need_fail:
            p = 1.0
            for s in st:
                p *= q if s else 1.0 - q
            ind += p
    return ind + beta * u1


def sweep():
    u1 = c.a36("reliability")["u1_per_demand"]
    rows = []
    for b in [0.0] + list(c.a36("reliability")["beta_list"]):
        rows.append((b, m.one_oo_two_unavail(u1, b),
                     enumerate_unavail(u1, b, 2, 2),
                     m.two_oo_three_unavail(u1, b),
                     enumerate_unavail(u1, b, 3, 2)))
    return u1, rows
# [end: solve]


def main():
    u1, rows = sweep()
    r = Report()
    r.table(["beta", "1oo2 form", "1oo2 enum", "2oo3 form", "2oo3 enum"],
            [list(x) for x in rows], [".2f"] + [".4e"] * 4)
    r.line()
    r.kv("largest |form - enum| / form", max(
        max(abs(a - b) / a, abs(d - e) / d) for _, a, b, d, e in rows),
        ".1e")
    r.kv("2oo3 / 1oo2 at beta 0.2 (base 1oo2)", rows[-1][3] / rows[-1][1],
         ".3f")
    r.kv("2oo3 / 1oo2 at beta 0 (base 1oo2)", rows[0][3] / rows[0][1], ".3f")
    r.save(c.out("we6_ccf"))


if __name__ == "__main__":
    main()
