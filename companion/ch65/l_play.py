r"""The puzzle of Chapter 65 played on the calendar, attempt after attempt (A-1296): an attempt runs until the
first interface that does not work, the day is lost, the fault is repaired, the next attempt begins.  Written
apart from l_vial.days(), which adds expected values; nothing here calls it.  The same player changes the
rules of the puzzle one at a time.  Raw strings only."""
import itertools
import math
import random

import common as c
from common import Rep as Report

PZ = c.A("puzzle")
LINE = [j for j in PZ["interfaces"] if j[2] == "sub"]             # in the order in which an attempt meets them
LINE = [j for j in LINE if j[3] == "before"] + [j for j in LINE if j[3] == "after"]
NAME = [j[0] + ">" + j[1] for j in LINE]
EARLY = {n for n, j in zip(NAME, LINE) if j[3] == "before"}
WHO = {"now": set(), "all": set(NAME), "after": set(NAME) - EARLY}


def play(faults, alone, crews=1, twice=False, late=()):
    """Days until the vial.  faults: set of interfaces that do not work; alone: those tested alone first;
    crews: how many separate tests can go on at the same time (repairs stay one after another);
    twice: a repaired interface is tested alone once more; late: early interfaces whose fault shows only
    after the beam is on."""
    faults, clock = set(faults), 0.0
    queue = [n for n in NAME if n in alone]
    while queue:                                                 # one round of separate tests
        now, queue = queue[:crews], queue[crews:]
        clock += PZ["test_d"]
        for n in now:
            if n in faults:
                clock += PZ["repair_d"] + (PZ["test_d"] if twice else 0.0)
                faults.discard(n)
    order = [n for n in NAME if n in EARLY and n not in late] + [n for n in NAME if n not in EARLY or n in late]
    while True:                                                  # whole attempts
        stop = next((n for n in order if n in faults), None)
        if stop is None:
            return clock + PZ["good_run_d"]
        clock += PZ["lost_before_d"] if stop in EARLY and stop not in late else PZ["lost_after_d"]
        clock += PZ["repair_d"]
        faults.discard(stop)


def exact(alone, p=None, **kw):
    """Mean over all 128 sets of faults, each played to its end."""
    p = PZ["p_fault"] if p is None else p
    tot = 0.0
    for z in range(len(NAME) + 1):
        for f in itertools.combinations(NAME, z):
            tot += p ** z * (1 - p) ** (len(NAME) - z) * play(f, alone, **kw)
    return tot


def histories(n, seed):
    """n campuses with drawn faults; the three plans meet the SAME faults."""
    rng = random.Random(seed)
    s = {k: [0.0, 0.0] for k in WHO}
    cnt = dict.fromkeys(("after<now", "after<all", "all<now", "after first of the three"), 0)
    good = 0
    for _ in range(n):
        f = {x for x in NAME if rng.random() < PZ["p_fault"]}
        good += not f
        d = {k: play(f, a) for k, a in WHO.items()}
        for k, v in d.items():
            s[k][0] += v
            s[k][1] += v * v
        cnt["after<now"] += d["after"] < d["now"]
        cnt["after<all"] += d["after"] < d["all"]
        cnt["all<now"] += d["all"] < d["now"]
        cnt["after first of the three"] += d["after"] < min(d["now"], d["all"])
    out = {k: (a / n, math.sqrt((b / n - (a / n) ** 2) / (n - 1))) for k, (a, b) in s.items()}
    return out, {k: v / n for k, v in cnt.items()}, good / n


WATER = NAME[[j[0] for j in LINE].index("CW")]
RULES = {"base": {}, "crews2": {"crews": 2}, "crews3": {"crews": 3}, "crews7": {"crews": 7}, "twice": {"twice": True},
         "water": {"late": (WATER,)}}


def other_rules():
    return {k: {q: exact(a, **kw) for q, a in WHO.items()} for k, kw in RULES.items()}


def main():
    r = Report()
    r.line("days until the first vial, every one of 128 sets of faults played to the end")
    r.table(["rule", "at once", "all seven", "four after"], [[k, v["now"], v["all"], v["after"]] for k, v in other_rules().items()], ["", ".2f", ".2f", ".2f"])
    r.kv("water late, five tested alone", exact(WHO["after"] | {WATER}, late=(WATER,)), ".2f", "d")
    n = 200000
    h, cnt, good = histories(n, c.MC["seed"])
    r.line(f"drawn faults, {n} campuses, seed {c.MC['seed']}")
    for k, (a, b) in h.items():
        r.line(f"  {k}: {a:.3f} +- {b:.3f}")
    for k, v in cnt.items():
        r.kv("  share " + k, v, ".3f")
    r.kv("  first attempt good", good, ".4f")
    if __name__ == "__main__":
        r.save(c.out("l_play"))


if __name__ == "__main__":
    main()
