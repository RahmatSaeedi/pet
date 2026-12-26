"""Design studio DS-VI, tasks 1 and 2: one event of the catalogue (loss of the
grid), the functions it touches, how often it comes, and what share of the
catalogue it is.

Reads the event catalogue and the frequency bins of Chapter 37 and the
initiating-event frequencies of Chapter 38 from the register, by name. The third
frequency (0.1 per year) is the invented example of lesson ch36-e-states; no
register entry holds it, so it is typed here once, with this note.

Writes expected/ds6_pie.txt.
"""
from __future__ import annotations

import math

from ds6_lib import R, Report, val

F36 = 0.1            # per year, invented example of lesson sec-ch36-e-states
LIFE = 40            # years, the life used by the same lesson
OUT = "companion/ch40/expected/ds6_pie.txt"


def plant_state(f: float) -> str:
    b = R("ch37.freq_bins")
    if f >= b["aoo_min_per_a"]:
        return "AOO"
    return "DBA" if f >= b["dba_min_per_a"] else "rarer"


# [start: event]
def event() -> dict:
    cat = R("ch37.pie_catalogue")
    e1 = next(e for e in cat if e["id"] == "E1")
    e2 = next(e for e in cat if e["id"] == "E2")
    return dict(e1=e1, e2=e2, n=len(cat), total=sum(e["f"] for e in cat),
                state1=plant_state(e1["f"]), state2=plant_state(e2["f"]))


def frequencies() -> dict:
    f = {37: float(event()["e1"]["f"]),
         38: float(R("psa.initiating_events")["loop_per_a"]), 36: F36}
    return {k: dict(f=x, mean=x * LIFE, one_year=1 - math.exp(-x),
                    state=plant_state(x)) for k, x in f.items()}
# [end: event]


# [start: coverage]
def coverage() -> dict:
    """The same single event counted in two ways, and the second way again with
    Chapter 38's and Chapter 36's frequency put in its place and NOTHING else
    changed. The sum of the other 25 events never moves."""
    e, f = event(), frequencies()
    rest = e["total"] - e["e1"]["f"]
    return dict(events=1 / e["n"], freq=e["e1"]["f"] / e["total"], rest=rest,
                freq38=f[38]["f"] / (rest + f[38]["f"]),
                freq36=f[36]["f"] / (rest + f[36]["f"]))
# [end: coverage]


def main():
    e, f, c = event(), frequencies(), coverage()
    r = Report()
    r.line("DS-VI tasks 1 and 2: the loss of the grid in the catalogue")
    r.kv("events in the catalogue", e["n"], "d")
    r.kv("  (published key)", val(37, "pie.catalogue_events"), ".0f")
    r.kv("sum of their frequencies", e["total"], ".4f", "/a")
    for k in ("e1", "e2"):
        r.kv(f"{e[k]['id']}: frequency", e[k]["f"], "g", "/a")
        r.kv(f"{e[k]['id']}: functions touched directly", e[k]["fn"])
    r.kv("E1 / E2 plant state", f"{e['state1']} / {e['state2']}")
    r.line()
    r.line(f"three frequencies of the same event, and a life of {LIFE} a")
    r.table(["chapter", "f /a", "mean number", "P(>=1 in 1 a)", "state"],
            [[k, x["f"], x["mean"], x["one_year"], x["state"]] for k, x in f.items()],
            ["d", ".1f", ".0f", ".3f", "s"])
    r.line()
    r.line("share of the catalogue that this ONE event is")
    r.kv("counted by events", c["events"], ".4f")
    r.kv("counted by frequency", c["freq"], ".4f")
    r.kv("sum of the other 25", c["rest"], ".4f", "/a")
    r.kv("by frequency, with 0.2 in place of 1", c["freq38"], ".4f")
    r.kv("by frequency, with 0.1 in place of 1", c["freq36"], ".4f")
    r.save(OUT)


if __name__ == "__main__":
    main()
