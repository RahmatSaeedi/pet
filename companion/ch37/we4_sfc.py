"""WE 37-4 (G): single-failure table of a generic two-train function.
Hand route: reasoning on the structure; code route 1: minimal cut sets;
code route 2: brute-force enumeration of every state of the components."""
import itertools

import common as c
from homayoun.report import Report

m = c.own
names = ["pumpA", "valveA", "hxA", "pumpB", "valveB", "hxB", "busA", "sigA",
         "busB", "sigB"]
A = {"pumpA", "valveA", "hxA", "busA", "sigA"}
B = {"pumpB", "valveB", "hxB", "busB", "sigB"}
ok = lambda F: (not (A & F)) or (not (B & F))  # noqa: E731
r = Report()
r.line("WE 37-4: two trains, supports separated: enumeration of all states")
tot = 0
fail = 0
by_order = {}
for k in range(len(names) + 1):
    n_fail = 0
    for combo in itertools.combinations(names, k):
        tot += 1
        if not ok(set(combo)):
            fail += 1
            n_fail += 1
    by_order[k] = n_fail
rows = [[k, len(list(itertools.combinations(names, k))), v]
        for k, v in by_order.items()]
r.table(["failed components", "states", "function lost"], rows,
        ["d", "d", "d"])
r.kv("states total", tot)
r.kv("states with the function lost", fail)
r.kv("states with the function kept", tot - fail)
singles, cuts = m.failure_sets({n: "" for n in names}, ok, 3)
r.kv("single failures that defeat it", len(singles))
r.kv("minimal cut sets of order 2", sum(1 for x in cuts if len(x) == 2))
r.line("(hand: a cut set must hit both trains: 5 x 5 = 25 pairs)")
r.kv("hand count of pairs", 5 * 5)
# keeps = states where at least one train is fully intact
k_hand = 0
for sA in range(2):
    pass
r.kv("hand count of states kept: both intact + exactly one train intact",
     2 ** 10 - (2 ** 5 - 1) * (2 ** 5 - 1))
r.save(c.out("we4_sfc"))
