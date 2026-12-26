r"""Chapter 62, the opening puzzle (A-1237): ten orders, each on time nine times in ten.

Two worlds with the SAME record of every single supplier: (1) the ten are independent; (2) with
probability q one harbour closes and adds D days to all ten.  In world 2 the planned margin is found
so that the record of each supplier is still 0.9.  Then four remedies and a test of every statement
against changes of all inputs by 10, 25 and 50 per cent.  Raw strings only."""
import math
import random

import common as c
import model as m
from homayoun.report import Report

P = c.A("opening")
BASE = dict(n=P["n_items"], late=1.0 - P["p_on_time"], sd=P["sd_days"], q=P["q_harbour"], D=P["harbour_days"],
            x=P["earlier_days"])


def margin(late, sd, q, D):
    """Days between the planned arrival and the needed day for which one item is late with probability late."""
    return m.solve_bisect(lambda a: (1 - q) * m.Phi(a / sd) + q * m.Phi((a - D) / sd) - (1 - late), -10 * sd, 10 * sd + D)


def on_time(a, n, sd, q, D):
    return (1 - q) * m.Phi(a / sd) ** n + q * m.Phi((a - D) / sd) ** n


def k_or_more_late(k, a, n, sd, q, D):
    s = 0.0
    for w, p in ((1 - q, m.Phi(a / sd)), (q, m.Phi((a - D) / sd))):
        s += w * sum(math.comb(n, j) * (1 - p) ** j * p ** (n - j) for j in range(k, n + 1))
    return s


def mean_delay(a, n, sd, q, D, steps=200):
    """E[max(0, latest arrival - needed day)] = integral of P(latest > needed day + t) over t > 0."""
    top = 8 * sd + D
    h = top / steps
    return h * sum(1 - on_time(a + (i + 0.5) * h, n, sd, q, D) for i in range(steps))


def world(n, late, sd, q, D, x, harbour):
    qq = q if harbour else 0.0
    a = margin(late, sd, qq, D)
    half = max(1, n // 2)
    return dict(margin=a, all=on_time(a, n, sd, qq, D), one=on_time(a, n - 1, sd, qq, D),
                merged=on_time(a, half, sd, qq, D), earlier=on_time(a + x, n, sd, qq, D),
                second_route=on_time(a, n, sd, 0.0, D), many=k_or_more_late((n + 1) // 2, a, n, sd, qq, D),
                delay=mean_delay(a, n, sd, qq, D), delay_earlier=mean_delay(a + x, n, sd, qq, D),
                delay_second=mean_delay(a, n, sd, 0.0, D), delay_both=mean_delay(a + x, n, sd, 0.0, D),
                p_open=m.Phi(a / sd), p_closed=m.Phi((a - D) / sd))


CLAIMS = {
    "earlier beats a second harbour (on time)": lambda a, b: b["earlier"] > b["second_route"],
    "late more likely than on time (independent)": lambda i, h: i["all"] < 0.5,
    "with the harbour, all on time is MORE likely": lambda i, h: h["all"] > i["all"],
    "with the harbour, half or more late is more likely": lambda i, h: h["many"] > i["many"],
    "  ... at least ten times more likely": lambda i, h: h["many"] > 10 * i["many"],
    "earlier > half the orders > one perfect (indep.)": lambda i, h: i["earlier"] > i["merged"] > i["one"],
    "earlier > half the orders > one perfect (harbour)": lambda i, h: h["earlier"] > h["merged"] > h["one"],
    "one perfect supplier adds less than 0.1 (both)": lambda i, h: i["one"] - i["all"] < 0.1 and h["one"] - h["all"] < 0.1,
    "all earlier: more delay left with the harbour": lambda i, h: h["delay_earlier"] > i["delay_earlier"],
    "all earlier: harbour is most of the delay left": lambda i, h: h["delay_earlier"] > 2 * h["delay_both"],
}


def vary(frac, rnd):
    v = {k: BASE[k] * (1 + rnd.uniform(-frac, frac)) for k in BASE}
    v["n"] = max(2, round(v["n"]))
    return v


def main(save=False):
    r = Report()
    i, h = world(**BASE, harbour=False), world(**BASE, harbour=True)
    r.line("Ten orders; every supplier on time with probability 0.90 (A-1237)")
    r.line("scatter 20 d; harbour closes with 0.05 and adds 60 d to all")
    r.line()
    rows = [[t, i[k], h[k]] for t, k in (("planned margin, d", "margin"), ("one item on time, harbour open", "p_open"),
            ("one item on time, harbour closed", "p_closed"), ("all ten on time", "all"), ("  one supplier made perfect", "one"),
            ("  five orders in place of ten", "merged"), ("  all ordered 21 d earlier", "earlier"),
            ("  second harbour, same dates", "second_route"), ("five or more late", "many"), ("mean delay of the opening, d", "delay"),
            ("  all ordered 21 d earlier, d", "delay_earlier"), ("  second harbour, d", "delay_second"),
            ("  both, d", "delay_both"))]
    r.table(["quantity", "independent", "one harbour"], rows, ["", ".4f", ".4f"])
    r.line()
    r.line("One input at a time, -50 to +50 per cent: does the statement hold?")
    names = list(CLAIMS)
    for t in names:
        bad = []
        for k in BASE:
            for f in (-.5, -.25, -.1, .1, .25, .5):
                v = dict(BASE)
                v[k] = BASE[k] * (1 + f)
                v["n"] = max(2, round(v["n"]))
                if not CLAIMS[t](world(**v, harbour=False), world(**v, harbour=True)):
                    bad.append(f"{k}{100 * f:+.0f}")
        r.line(f"{t}: {'always' if not bad else 'fails ' + ' '.join(bad)}"[:78])
    r.line()
    r.line(f"All inputs at once, uniform, {P['vary_n']} cases: share of cases in which it holds")
    shares = {t: [] for t in names}
    for f in P["vary"]:
        rnd = random.Random(P["vary_seed"])
        cnt = dict.fromkeys(names, 0)
        for _ in range(P["vary_n"]):
            v = vary(f, rnd)
            a, b = world(**v, harbour=False), world(**v, harbour=True)
            for t in names:
                cnt[t] += CLAIMS[t](a, b)
        for t in names:
            shares[t].append(cnt[t] / P["vary_n"])
    r.table(["statement", "10 %", "25 %", "50 %"], [[t] + shares[t] for t in names], ["", ".3f", ".3f", ".3f"])
    r.line()
    r.line("Another shape, same record 0.90: delay exponential with mean 20 d after a")
    r.line("fixed earliest day (independent orders)")
    tail = 0.1 * math.exp(-BASE["x"] / 20.0)
    r.table(["remedy", "normal", "exponential"], [["all ten on time", i["all"], 0.9 ** 10], ["one supplier made perfect", i["one"], 0.9 ** 9],
            ["five orders in place of ten", i["merged"], 0.9 ** 5], ["all ordered 21 d earlier", i["earlier"], (1 - tail) ** 10]], ["", ".4f", ".4f"])
    if not save:
        print(r.text())
    if save:
        r.save(c.out("l_puzzle"))
    return i, h, shares


if __name__ == "__main__":
    main(True)
