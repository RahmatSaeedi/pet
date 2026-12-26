r"""Chapter 73, the puzzle: both groups rise and the region falls.

Three kinds of result, kept apart:
  exact     the region's share is a weighted mean; condition for the reversal; bounds for 500 new patients
  finding   how often the reversal occurs when four shares and two mixes are drawn at random
  open      whether access improved: the table does not say
Run from the project root:  python -X utf8 companion/ch73/l_puzzle.py"""
import math

import numpy as np

import common as c
import model as m

P = c.PZ
N0, N1 = P["n_before"], P["n_after"]          # [city, village] patients
G0, G1 = P["on_time_before"], P["on_time_after"]  # patients examined within two weeks


def region():
    p0 = [g / n for g, n in zip(G0, N0)]
    p1 = [g / n for g, n in zip(G1, N1)]
    w0, w1 = N0[1] / sum(N0), N1[1] / sum(N1)
    S0, S1 = sum(G0) / sum(N0), sum(G1) / sum(N1)
    return dict(p0=p0, p1=p1, w0=w0, w1=w1, S0=S0, S1=S1)


def least_village(city=900):
    """fewest village patients (with `city` city patients and the new shares) for which the region falls"""
    r = region()
    v = 0
    while (city * r["p1"][0] + v * r["p1"][1]) / (city + v) >= r["S0"] - 1e-12:
        v += 1
    return v


def newcomers():
    """share within two weeks BEFORE, had the 500 people who are new in the table been counted too"""
    new = N1[1] - N0[1]
    tot = sum(N0) + new
    lo, hi = sum(G0) / tot, (sum(G0) + new) / tot
    even = region()["S1"] * tot - sum(G0)      # how many of the new ones on time before make the two years equal
    return dict(new=new, lo=lo, hi=hi, even=even)


def still_waiting(u):
    """u people of unknown past who have waited more than two weeks and are in no table yet:
    bounds of the share before, and the share after, for all 1500 + u"""
    q, tot = newcomers(), sum(N1) + u
    return sum(G0) / tot, (sum(G0) + q["new"] + u) / tot, sum(G1) / tot


def rule_of_the_plan():
    """the plan applied to the puzzle, group by group: rise, and twice its standard error"""
    r = region()
    return [(r["p1"][i] - r["p0"][i], 2 * m.se_diff(r["p0"][i], N0[i], r["p1"][i], N1[i])) for i in (0, 1)]


def reversal_share(rng, n, kind, rise=0.1):
    """share of random cases in which the total falls although both groups rise"""
    if kind == "free":            # four shares and two mixes uniform on 0..1; keep the cases in which both groups rise
        a, b = np.sort(rng.random((2, n, 2)), axis=2)
        w = rng.random((n, 2))
    else:                         # like the puzzle: rises of 0 to `rise`, start shares 0.2 to 0.9, mix moves by at most `kind`
        s = 0.2 + 0.7 * rng.random((n, 2))
        a = np.stack([s[:, 0], s[:, 0] + rise * rng.random(n)], 1)
        b = np.stack([s[:, 1], s[:, 1] + rise * rng.random(n)], 1)
        w0 = rng.random(n)
        w1 = np.clip(w0 + kind * (2 * rng.random(n) - 1), 0, 1)
        w = np.stack([w0, w1], 1)
    S0 = (1 - w[:, 0]) * a[:, 0] + w[:, 0] * b[:, 0]
    S1 = (1 - w[:, 1]) * a[:, 1] + w[:, 1] * b[:, 1]
    p = float((S1 < S0).mean())
    return p, math.sqrt(p * (1 - p) / n)


if __name__ == "__main__":
    r = region()
    R = c.Rep()
    R.line("Region of the puzzle (invented patients)")
    R.table(["", "before", "after"], [["city", r["p0"][0], r["p1"][0]], ["villages", r["p0"][1], r["p1"][1]],
                                      ["village fraction", r["w0"], r["w1"]], ["region", r["S0"], r["S1"]]], ["", ".3f", ".3f"])
    imp, shift = m.mix_split(r["p0"], r["p1"], r["w0"], r["w1"])
    R.line().kv("change of the region", r["S1"] - r["S0"], "+.3f")
    R.kv("from the groups (new mix)", imp, "+.3f").kv("from the mix (old shares)", shift, "+.3f")
    i2, s2 = m.mix_split_old(r["p0"], r["p1"], r["w0"], r["w1"])
    R.kv("the other split: old mix, new shares", f"{i2:+.3f}, {s2:+.3f}", width=40)
    R.kv("village fraction above which it falls", m.mix_threshold(r["p1"], r["S0"]), ".4f")
    R.kv("village patients with 900 city", least_village(), "d")
    for nm, w in (("old mix", r["w0"]), ("new mix", r["w1"])):
        a, b = m.mix(r["p0"], w), m.mix(r["p1"], w)
        R.kv(f"fixed weights, {nm}", f"{a:.3f} -> {b:.3f} ({b - a:+.3f})")
    q = newcomers()
    R.line().line("The 500 people who were not in the table before, counted before as well:")
    R.kv("none of them on time before", q["lo"], ".3f").kv("all of them on time before", q["hi"], ".3f")
    R.kv("after", r["S1"], ".3f").kv("equal if on time before", q["even"], ".1f", f"of {q['new']}")
    a, b, e = still_waiting(100)
    R.kv("with 100 people still waiting", f"before {a:.3f} ... {b:.3f}, after {e:.3f}")
    R.kv("old villages 30 %, newcomers 54 %", f"{(100 * .30 + 500 * .54) / 600:.3f}", width=40)
    R.line().line("The rule of the plan on this table (rise, twice its standard error)")
    for nm, (x, y) in zip(("city", "villages"), rule_of_the_plan()):
        R.kv(nm, f"{x:.3f}, {y:.4f}: {'larger than chance' if x > y else 'not larger than chance'}")
    rng = np.random.default_rng(7373)
    n = 400000
    R.line().line(f"How often does the region fall although both groups rise? ({n} draws, seed 7373)")
    for nm, k in (("shares and mixes anything", "free"), ("rise 0-10 points, mix moves <= 0.1", 0.1), ("same, mix moves <= 0.3", 0.3), ("same, mix moves <= 1", 1.0), ("same, mix unchanged", 0.0)):
        p, se = reversal_share(rng, n, k)
        R.kv(nm, f"{100 * p:.2f} % (se {100 * se:.2f})", width=40)
    for rise in (0.02, 0.30):
        p, se = reversal_share(rng, n, 0.3, rise)
        R.kv(f"rise 0-{100 * rise:.0f} points, mix moves <= 0.3", f"{100 * p:.2f} % (se {100 * se:.2f})", width=40)
    R.save(c.out("l_puzzle"))
