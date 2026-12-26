"""Lesson sec-ch36-h-culture: how the human and organisational layer enters
the arithmetic of redundancy: a misalignment probability per maintenance
q_h and a shared-crew fraction beta. Uses the 1oo2 form of Chapter 5.
Output: expected/l_h_culture.txt"""
import common as c
from common import Report, m


# [start: solve]
def grid():
    a = c.a36("reliability")
    h = c.a36("human_error")
    u1 = a["u1_per_demand"]
    rows = []
    for q in h["q_misalign_list"]:
        for b in h["beta_shared_crew"]:
            u = u1 + q
            # one crew: the share b of the human error is common as well;
            # two crews: only the valves' own share b u1 stays common
            two = ((1 - b) * u1 + q) ** 2 + b * u1
            rows.append((q, b, u, m.one_oo_two_unavail(u, b), two))
    base = m.one_oo_two_unavail(u1, 0.1)
    return u1, base, rows
# [end: solve]


def main():
    u1, base, rows = grid()
    r = Report()
    r.kv("one train, hardware only", u1, ".1e")
    r.kv("1oo2 hardware only, beta 0.1", base, ".2e")
    r.line()
    r.table(["q_h", "beta", "train U", "one crew", "two crews", "ratio"],
            [[q, b, u, U, t, U / t] for q, b, u, U, t in rows],
            [".0e", ".2f", ".3e", ".3e", ".3e", ".2f"])
    r.save(c.out("l_h_culture"))


if __name__ == "__main__":
    main()
