r"""DS-XI: which inputs turn the answer of the studio? Each input alone, then all together.

  A       the missing stage of tests moves the 80 per cent day more than either rival does. The rivals are kept under
          their own names and signs: "corr" (a common cause of all 18 durations; later) and "fixed" (manufacture and
          shipping held at their planned length; earlier).
  budget  what the idle days add to the budget if the old day stays announced, and the largest part of it that the
          two risks can share with it. The share is part of the same days, so it can never exceed the idle money:
          that order is a theorem and is not counted here as a test.
The share of draws in which A holds belongs to the ranges chosen here; it is no probability of a plan."""
import json
import os

import numpy as np

import ds11_plan as S
from homayoun.report import ROOT, Report

P = S.P
INPUTS = {"dur62": "durations of the 18 activities", "sd62": "spread of those durations", "dur65": "durations of the tests and holds", "fail65": "chance that a test fails",
          "idle": "cost of an idle day", "prob": "chance of the two risks", "med": "size of the two risks", "lines": "spread of the cost lines", "corr": "common cause of the durations"}


def answer(d, **f):
    g = {k: f.get(k, 1.0) for k in INPUTS}
    t1 = d.install(sd=g["sd62"], dur=g["dur62"])
    t1c = d.install(corr=min(0.95, P["date_corr"] * g["corr"]), sd=g["sd62"], dur=g["dur62"])
    t1s = d.install(sd=g["sd62"], dur=g["dur62"], fixed=S.BUY)
    t2 = d.tests(dur=g["dur65"], fail=g["fail65"])[0]
    t2n = d.tests(dur=g["dur65"], fail=0.0)[0]
    old = S.q80(t1)
    stage = S.q80(t1 + t2) - old
    rival = {"corr": S.q80(t1c) - old, "fixed": S.q80(t1s) - old}
    big = max(rival, key=lambda k: abs(rival[k]))
    lines, risks = d.money(sd=g["lines"])
    x = lines + sum(v for k, v in risks.items() if k not in (S.SLIP, S.REWORK))
    for k in (S.SLIP, S.REWORK):
        p, med, sd = S.RK[k]
        x = x + (d.ur[k] < min(1.0, p * g["prob"])) * med * g["med"] * np.exp(sd * d.zr[k])
    rate = S.IDLE * g["idle"]
    late = S.over(t1 + t2, old)
    return {"stage": stage, "rival_corr": rival["corr"], "rival_fixed": rival["fixed"], "largest_rival": big, "ratio": stage / abs(rival[big]),
            "idle_mean": rate * float(late.mean()), "budget": S.q80(x),
            "common_part": rate * float((late - S.over(t1s + t2n, old)).mean()), "A": stage > abs(rival[big])}


def main():
    d = S.Draw(int(P["turn_n"]), int(P["turn_seed"]))
    o = {"base": answer(d), "single": {}, "joint": {}, "edge": {}}
    for k in INPUTS:
        o["single"][k] = [dict(step=s, **answer(d, **{k: 1.0 + s})) for h in P["steps"] for s in (-h, h)]
    rng = np.random.default_rng(int(P["turn_seed"]) + 1)
    small = S.Draw(4000, int(P["turn_seed"]) + 2)
    for h, nset in zip(P["steps"], P["turn_draws"]):
        sets = [{k: 1.0 + rng.uniform(-h, h) for k in INPUTS} for _ in range(int(nset))]
        hits = [answer(small, **s) for s in sets]
        # near the border 4000 histories are too few: decide those sets again with the large set of random numbers
        for i, a in enumerate(hits):
            if a["ratio"] < 1.15:
                hits[i] = answer(d, **sets[i])
        pct = [100 * a["idle_mean"] / a["budget"] for a in hits]
        o["joint"][str(h)] = {"n": len(hits), "turned": sum(not a["A"] for a in hits), "worst_ratio": float(min(a["ratio"] for a in hits)),
                              "turned_by": [a["largest_rival"] for a in hits if not a["A"]], "budget_pct_max": max(pct), "budget_pct_min": min(pct)}
    # a corner chosen against A, 50 per cent each way
    o["corner_A"] = answer(d, dur65=0.5, fail65=0.5, dur62=1.5, sd62=1.5, corr=1.5)
    # edge: how much of the test time must be left after the installation for A to hold
    lo, hi = 0.02, 1.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if answer(d, dur65=mid)["A"] else (mid, hi)
    o["edge"]["dur65_A"] = hi
    o["half_left"] = answer(d, dur65=0.5)["stage"]
    return o


if __name__ == "__main__":
    o = main()
    r = Report()
    r.line("DS-XI: what turns the answer? (see the head of ds11_turn.py)")
    b = o["base"]
    r.line(f"base: stage {b['stage']:+.1f} d; common cause {b['rival_corr']:+.1f} d; fixed purchase {b['rival_fixed']:+.1f} d")
    r.line(f"idle days in the budget {b['idle_mean']:+.3f} Mcu; common part at most {b['common_part']:.3f} Mcu")
    r.table(["input", "change", "stage", "corr", "fixed", "idle Mcu", "common", "A"], [[k, f"{x['step']:+.0%}", x["stage"], x["rival_corr"], x["rival_fixed"], x["idle_mean"], x["common_part"], "Y" if x["A"] else "n"] for k, v in o["single"].items() for x in v], ["", "", ".1f", "+.1f", "+.1f", "+.3f", ".3f", ""])
    r.line("all nine inputs at once, uniform in the range")
    r.table(["range", "sets", "A turned", "least ratio", "budget % from", "to"], [[k, v["n"], v["turned"], v["worst_ratio"], v["budget_pct_min"], v["budget_pct_max"]] for k, v in o["joint"].items()], ["", "d", "d", ".3f", ".2f", ".2f"])
    x = o["corner_A"]
    r.line(f"corner: stage {x['stage']:+.1f} d; common cause {x['rival_corr']:+.1f} d; fixed purchase {x['rival_fixed']:+.1f} d")
    r.kv("edge: share of the test time left", o["edge"]["dur65_A"], ".3f")
    r.save("companion/ch69/expected/ds11_turn.txt")
    with open(os.path.join(ROOT, "companion", "ch69", "expected", "ds11_turn.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(o, fh, indent=1, default=lambda v: v.item())
