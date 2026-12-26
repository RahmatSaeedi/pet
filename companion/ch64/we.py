r"""Worked examples 64-1 to 64-6.  Every number of the text is printed here."""
import math

import common as c
import l_record as lr
import l_weld as lw
import model as m
from common import Report

I, RW, N, TO = c.WEI, c.RW, c.NCR, c.TO


def we1(r):
    r.line("WE 64-1: planned, built, rejected welds; hours (cumulative)")
    h = I["hours_per_weld_planned"]
    for (pl, bu, rj), used in zip(I["weld_progress"], I["hours_booked_cumulative"]):
        r.line(f"  plan {pl * h:.0f} h, earned {(bu - rj) * h:.0f} h, booked {used:.0f} h: SPI {(bu - rj) / pl:.3f}, CPI {(bu - rj) * h / used:.3f};"
               f" counting rejected ones {bu / pl:.3f}, {bu * h / used:.3f}")
    rj = I["weld_progress"][-1][2]
    att = rj * m.repair_attempts(RW["s_redefect"])
    each = I["hours_per_repair_attempt"] + (1 + RW["adj_per_repair"]) * I["hours_per_retest"]
    r.kv("repairs of the rejected, hours each, all", f"{att:.2f}, {each:.1f}, {att * each:.0f}")


def we2(r):
    r.line("WE 64-2: limits of the chart from which weeks?")
    x = [k for _, k in lr.series()]
    n = N["n_sub"]
    for name, part in (("all 24 weeks", x), ("first 14 weeks", x[:14])):
        p = sum(part) / (n * len(part))
        lim = n * m.p_limits(p, n)[1]
        r.kv(name, f"sum {sum(part)}, mean {n * p:.2f}, sd {math.sqrt(n * p * (1 - p)):.2f}, limit {lim:.1f}, alarms in weeks {[t + 1 for t, k in enumerate(x) if k > lim]}")
    lim = n * m.p_limits(N["p0"], n)[1]
    r.kv("4 % known beforehand", f"limit {lim:.1f}, alarms {[t + 1 for t, k in enumerate(x) if k > lim]}")


def we3(r):
    r.line("WE 64-3: missing papers by system and by kind")
    q, k = TO["q_types"], TO["components"]
    r.kv("files, papers", f"{sum(k)}, {6 * sum(k)}")
    r.line("  by system: " + ", ".join(f"{x * sum(1 - y for y in q):.1f}" for x in k))
    r.line("  by kind: " + ", ".join(f"{sum(k) * (1 - y):.1f}" for y in q))
    r.kv("all", sum(k) * sum(1 - y for y in q), ".1f")
    r.kv("kind 5 from 0.90 to 0.95: all", sum(k) * (sum(1 - y for y in q) - .05), ".1f")


def we4(r):
    r.line("WE 64-4: ten results, mean 41.2, sd 4.1 MPa")
    k = m.k_unknown_sigma(.05, .95, 10)
    r.kv("sd from the ten", f"k {k:.3f}, limit {41.2 - k * 4.1:.1f}")
    k = m.k_known_sigma(.05, .95, 10)
    r.kv("sd 4.0 known", f"k {k:.3f}, limit {41.2 - k * 4.0:.1f}")
    r.kv("scatter of an sd from ten results, relative", 1 / math.sqrt(18), ".2f")


def we5(r):
    r.line("WE 64-5: a hundred flaws of 3 mm")
    p1, p2 = m.pod_lognormal(3, lw.A50, lw.S), m.pod_lognormal(3, c.POD2["a50_2_mm"], c.POD2["s_ln_2"])
    r.kv("found by the first, by the other", f"{p1:.4f}, {p2:.4f}")
    r.kv("left after one look", 100 * (1 - p1), ".1f")
    r.kv("left after the other method", 100 * (1 - p1) * (1 - p2), ".1f")
    r.kv("if two looks were independent", 100 * (1 - p1) ** 2, ".1f")
    r.table(["share of the flaw", "same again"], [[q, 100 * lw.both_miss(3., q)] for q in (.10, .25, lw.RHO, .75)], [".2f", ".1f"])


def we6(r):
    r.line("WE 64-6: how many of 120?")
    first = lambda k, M: next(n for n in range(k + 1, 121) if m.seen_or_fewer(k, 120, M + 1, n) < .05)
    r.table(["at most bad in the wall", "none found", "one found"], [[M, first(0, M), first(1, M)] for M in (3, 6, 12)], ["d", "d", "d"])
    r.line("one plan: 41; if one is bad, on to 62; the sentence is then false with chance at most")
    for M0 in (3, 6, 12):
        n0, n1 = first(0, M0), first(1, M0)
        M = M0 + 1                                       # 0 of n0, or 1 of n0 and none among the rest
        q = m.hyper_p_none(120, M, n0) + (m.seen_or_fewer(1, 120, M, n0) - m.hyper_p_none(120, M, n0)) * m.hyper_p_none(120 - n0, M - 1, n1 - n0)
        r.line(f"  M = {M0}: {n0}, {n1}: {q:.4f}")
    r.kv("0 of 41, M = 7; 0 of 40", f"{m.hyper_p_none(120, 7, 41):.4f}, {m.hyper_p_none(120, 7, 40):.4f}")
    r.kv("(80/120)^7 and (79/120)^7", f"{(80 / 120) ** 7:.4f}, {(79 / 120) ** 7:.4f}")
    r.kv("lot of 1200, at most 60 bad, none found", next(n for n in range(1, 500) if m.hyper_p_none(1200, 61, n) < .05), "d")


if __name__ == "__main__":
    for i, f in enumerate((we1, we2, we3, we4, we5, we6), 1):
        r = Report()
        f(r)
        r.save(c.out(f"we{i}"))
