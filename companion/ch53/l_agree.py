"""Lessons c-two and e-div and the last page: the puzzle of the three chambers."""
import math

import agree as g
import common as c
import model as m
from homayoun.report import Report, write_csv

NAMES = {"standard": "same calibration standard", "drift": "same-direction drift",
         "supply": "same supply voltage", "position": "same vial position"}
r = Report()
full = tuple(g.CAUSES)
x = g.readings(full)
r.line("three readings of a true 100: " + ", ".join("%.2f" % v for v in x))
r.kv("median", g.median(x), ".3f")
r.kv("spread / median", 100 * g.spread(x), ".3f", "%")
r.kv("common error", 100 * g.error(full), ".3f", "%")
r.kv("plain sum of the shares", 100 * sum(g.SHARE.values()), ".2f", "%")
r.kv("root of the sum of squares of the shares", 100 * g.rss(), ".3f", "%")
dose = g.A["ordered_MBq"]
true_dose = dose / (g.median(x) / 100.0)
r.kv("dose drawn when the display says 250", dose / g.shared_factor(full), ".2f", "MBq")
r.kv("same with the median reading", true_dose, ".2f", "MBq")
r.kv("hospital reads more by", 100 * (1 / g.shared_factor(full) - 1), ".3f", "%")
hl = c.data.half_life("F-18") / 60.0
r.kv("clock difference that would explain it", math.log(1 / g.shared_factor(full)) * hl / math.log(2), ".2f", "min")
r.line()
r.line("all 16 subsets: common error, spread, wrong at %.1f %%?" % (100 * g.LIMIT))
rows = []
for s in g.subsets():
    xs = g.readings(s)
    rows.append(["+".join(s) or "none", 100 * g.error(s), 100 * g.spread(xs), "WRONG" if g.wrong(s) else "-"])
r.table(["present", "error %", "spread %", "verdict"], rows, ["", "+.2f", ".2f", ""], [34, 9, 9, 8])
r.line()
for k, v in g.verdict().items():
    r.line("%-10s needed: %-5s  enough alone: %s" % (k, v["needed"], v["enough_alone"]))
r.kv("both big causes together enough", str(g.wrong(["standard", "drift"])), "")
lo, hi = g.verdict_range()
r.kv("same verdict for limits from", 100 * lo, ".2f", "%")
r.kv("  to", 100 * hi, ".2f", "%")
r.line()
r.line("one chamber made different: spread against the agreement limit %.1f %%" % (100 * g.SPREAD))
sp = {}
for name, dif in (("own standard", {"standard"}), ("fresh calibration (no drift), same standard", {"drift"}),
                  ("own supply", {"supply"}), ("own standard and fresh", {"standard", "drift"})):
    xs = g.readings(full, differ={1: dif})
    sp[name] = g.spread(xs)
    r.line("%-43s %s  %.2f %%" % (name, " ".join("%.2f" % v for v in xs), 100 * g.spread(xs)))
r.line()
r.line("who sees what (error seen, %)")
r.kv("chambers against each other", 100 * g.spread(x), ".2f", "%")
since = 1 - (1 - g.SHARE["drift"]) * (1 - g.SHARE["supply"])
r.kv("today against the day of calibration (drift, supply)", 100 * since, ".2f", "%")
r.kv("limit of that check", g.A["self_check_limit_pct"], ".1f", "%")
r.kv("against a separate standard (all)", -100 * g.error(full), ".2f", "%")
r.line()
r.line("effect on a command level (invented variable, A-1043)")
from json import load  # noqa: E402
V = load(open(c.os.path.join(c.HERE, "expected", "valid.json"), encoding="utf-8"))
tsp = V["sp_tsp"]
r.kv("command level", tsp, ".3f", "a.u.")
r.kv("true value when a channel with the shared error shows it", tsp / g.shared_factor(full), ".3f", "a.u.")
r.line()
r.line("two thermometers at home: both 0.8 low, own scatter 0.2")
a, b = 20.3, 20.1
r.kv("difference seen", a - b, ".1f")
r.kv("mean", (a + b) / 2, ".2f")
r.kv("boiling point at 1.013 bar reads", 99.2, ".1f")
r.save(c.out("l_agree"))
c.publish(ag_err=g.error(full), ag_spread=g.spread(x), ag_lo=lo, ag_hi=hi, ag_rss=g.rss(), ag_dose=dose / g.shared_factor(full),
          ag_since=since)
write_csv("diagrams/data/ch53-subsets.csv", ["k", "err", "wrong"],
          [[i, -100 * g.error(s), int(g.wrong(s))] for i, s in enumerate(g.subsets())])
