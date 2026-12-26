r"""Chapter 73 worked examples (all inputs invented or read by name from Chapters 5 and 60)."""
import common as c
import l_supply as ls
import l_wait as lw
import model as m


def we1():
    per_day = c.RE["slots_per_day"]
    u1 = 1 - c.AVAIL5["onsite_cyclotron"]
    u2 = m.diverse_unavailability(c.AVAIL5["onsite_cyclotron"], c.AVAIL5["regional_supplier"], c.BETA)
    out = {}
    for nm, u, sc in (("now", u1, c.LOST60), ("second source", u2, c.LOST60), ("faster repair", u1, c.LOST60 * 56 / 82)):
        P = u * c.WORK_DAYS * per_day
        both = P * sc / ls.SLOTS
        out[nm] = (u * c.WORK_DAYS, P, sc, both, P + sc - both)
    return out


SER_A = [20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9]
SER_B = [17, 18, 17, 18, 17, 18, 12, 11, 12, 11, 12, 11]


def we2(y):
    pre, post = y[:6], y[6:]
    slope = (sum(pre[3:]) - sum(pre[:3])) / 9          # mean of the last three less mean of the first three, over three months
    mid = sum(pre) / 6                                 # value at month 3.5
    line = [mid + slope * (t - 3.5) for t in range(7, 13)]
    return sum(pre) / 6, sum(post) / 6, slope, sum(a - b for a, b in zip(post, line)) / 6


def two_lines(y):
    """distance of two separate least-squares lines at the moment of the change (month 6.5)"""
    t = list(range(1, 13))
    at = lambda a, b: sum(b) / 6 + (6.5 - sum(a) / 6) * sum((u - sum(a) / 6) * v for u, v in zip(a, b)) / 17.5
    return at(t[6:], y[6:]) - at(t[:6], y[:6])


PLAN_X = c.DI["after"]
PLAN_Y = [0.90, 0.84, 0.80, 0.75]


def we3():
    s = c.DI["share"]
    return {nm: (lw.dist(p), min(p), max(p) - min(p), m.weighted_gini(p, s)) for nm, p in (("now", c.DI["before"]), ("X", PLAN_X), ("Y", PLAN_Y))}


if __name__ == "__main__":
    R = c.Rep()
    R.line("1 From availability to lost slots (a year of 4500 slots)")
    R.table(["case", "days", "product", "scanner", "both", "total"], [[k, *v] for k, v in we1().items()], ["", ".2f", ".1f", ".1f", ".2f", ".1f"])
    R.line().line("2 Two series of monthly waits with the same two means")
    for nm, y in (("A", SER_A), ("B", SER_B)):
        R.line(nm + ": mean before {:.2f}, after {:.2f}, slope {:+.3f}, mean distance from the continued line {:+.2f}".format(*we2(y)) + f"; two lines at the change {two_lines(y):+.2f}")
    R.line().line("3 Four districts and two plans")
    R.table(["plan", "mean", "lowest", "gap", "Gini"], [[k, *v] for k, v in we3().items()], ["", ".4f", ".2f", ".2f", ".4f"])
    R.line().line("4 Bounds: 500 referrals each year")
    for nm, L, G in (("before", 470, 400), ("before, 70 missing", 430, 400), ("after", 490, 440)):
        R.kv(nm, "{:.3f} ... {:.3f}".format(G / 500, (G + 500 - L) / 500))
    R.save(c.out("we"))
