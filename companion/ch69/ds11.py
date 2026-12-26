r"""Two hand-over keys that Chapter 70 reads, computed from Chapter 69's own results: how far the mean length of
Chapter 62's network lies above its plan, and how far two simulations of that mean differ, in standard errors.
Every value is read by name. They carry the prefix ds11 for their readers; design studio DS-XI itself is computed by
ds11_plan.py, ds11_turn.py, ds11_tables.py and ds11_fig.py, which this program runs at its end.
Raw strings only.  Run from the project root: python -X utf8 companion/ch69/ds11.py"""
import json
import os
import runpy

import common as c
from homayoun.report import Report, ROOT

H = {62: c.H62, 69: c.read_json("companion/ch69/expected/handover.json")}
MAIN = __name__ == "__main__"


def key(ch, name):
    """One published key of chapter ch, by name; a missing key is an error, never a guess."""
    return float(H[ch][name]["value"])


# [start: sched]
plan = key(62, "chain.length_days")
mc62 = key(62, "chain.mean_length_days_random_durations")
mc69 = key(69, "sched.mean_length_days.lognormal")
gap = mc69 - plan
z_two = (mc69 - mc62) / c.V62["chain_mc_se"]
# [end: sched]

r = Report()
r.line("The mean length of Chapter 62's network against its plan")
r.kv("plan, deterministic (Ch 62)", plan, ".1f", "d")
r.kv("mean, Ch 62 (n 20000)", mc62, ".3f", "d")
r.kv("mean, Ch 69 (n 200000)", mc69, ".3f", "d")
r.kv("   difference of the two means", mc69 - mc62, ".3f", "d")
r.kv("   se of Ch 62's mean", c.V62["chain_mc_se"], ".4f", "d")
r.kv("   difference over that se", z_two, ".3f")
r.kv("gap, mean over plan", gap, ".3f", "d")
if MAIN:
    r.save(c.out("ds11_sched"))
    OUT = {"sched": {"plan": plan, "mc62": mc62, "mc69": mc69, "gap": gap, "z_two": z_two, "se62": c.V62["chain_mc_se"]}}
    with open(os.path.join(ROOT, "companion", "ch69", "expected", "ds11.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(OUT, fh, indent=1, ensure_ascii=False)
    for prog in ("ds11_plan", "ds11_turn", "ds11_tables", "ds11_fig"):
        runpy.run_path(os.path.join(ROOT, "companion", "ch69", prog + ".py"), run_name="__main__")
