"""Ruling on the puzzle: which conclusions survive when the invented numbers move?

Every share and the limit are varied independently and uniformly by +-10, 25, 50 per cent
(fixed seed). Own errors do not enter: the spread of the three readings is the same in all
sixteen subsets, whatever the shares. Teaching numbers (A-1048), no instrument."""
import numpy as np

import agree as g
import common as c
from homayoun.report import Report

SEED, N = 5361, 400_000
WID = (0.10, 0.25, 0.50)
BASE = np.array([g.SHARE[k] for k in g.CAUSES])           # standard, drift, supply, position


def err(s, on):
    """Size of the common error of the subset `on` for an array of share sets s (N, 4)."""
    f = np.ones(len(s))
    for i in on:
        f = f * (1.0 - s[:, i])
    return 1.0 - f


def table(width, vary_limit=True, rng=None):
    s = BASE * rng.uniform(1 - width, 1 + width, (N, 4))
    lim = g.LIMIT * (rng.uniform(1 - width, 1 + width, N) if vary_limit else np.ones(N))
    bad = lambda *on: err(s, on) > lim
    both = bad(0, 1)
    allw = bad(0, 1, 2, 3)
    same = both & ~bad(0, 2, 3) & ~bad(1, 2, 3)
    return {"all": allw, "both": both, "alone": ~bad(0) & ~bad(1), "std": allw & ~bad(1, 2, 3),
            "drift": allw & ~bad(0, 2, 3), "small": ~bad(2, 3), "same": same}


NAMES = {"all": "all four together pass the limit", "both": "standard and drift together are sufficient",
         "alone": "neither of the two is sufficient alone", "std": "standard is necessary",
         "drift": "drift is necessary", "small": "supply and position not sufficient together",
         "same": "exactly the same four subsets pass"}
rng = np.random.default_rng(SEED)
res = {w: table(w, True, rng) for w in WID}
r = Report()
r.line("share of %d draws in which each statement is true (seed %d)" % (N, SEED))
r.table(["statement"] + ["+-%.0f %%" % (100 * w) for w in WID],
        [[NAMES[k]] + [100 * float(res[w][k].mean()) for w in WID] for k in NAMES], ["", ".1f", ".1f", ".1f"], [48, 8, 8, 8])
r.kv("largest standard error of a share", 100 * 0.5 / N ** 0.5, ".2f", "points")
r.line("limit fixed, only the shares varied: drift is necessary")
r.line("  " + ", ".join("%.1f %%" % (100 * float(table(w, False, rng)["drift"].mean())) for w in WID))
no_drift = -g.error([k for k in g.CAUSES if k != "drift"])
r.kv("without drift", 100 * no_drift, ".3f", "%")
r.kv("  below the limit by", 100 * (g.LIMIT - no_drift), ".3f", "points")
rest = g.shared_factor(["supply", "position"])
r.kv("share of the standard above which drift is not needed", 100 * (1 - (1 - g.LIMIT) / rest), ".3f", "%")
r.kv("spread with no shared cause at all", 100 * g.spread(g.readings(())), ".3f", "%")
r.kv("spread with all four", 100 * g.spread(g.readings(tuple(g.CAUSES))), ".3f", "%")
r.kv("opposite drift: common error", 100 * (1 - 0.97 * 1.025 * 0.995 * 0.996), ".2f", "%")
r.kv("without supply; without position", "%.2f, %.2f" % tuple(100 * -g.error([k for k in g.CAUSES if k != x]) for x in ("supply", "position")), "%")
r.line()
r.line("one chamber made different (chamber 2): spread")
for nm, d in (("nothing", set()), ("own supply", {"supply"}), ("calibrated today, same standard", {"drift", "supply"}),
              ("own standard", {"standard"})):
    x = g.readings(tuple(g.CAUSES), differ={1: d})
    r.line("%-34s %s  spread %.2f %%" % (nm, ", ".join("%.2f" % v for v in x), 100 * g.spread(x)))
r.save(c.out("l_robust"))
c.publish(rb_drift10=res[0.10]["drift"].mean(), rb_both10=res[0.10]["both"].mean())
