r"""Chapter 70 hand-over: results only, six fields per key, all the book's own arithmetic (tag m)."""
import json
import os

import common as c
import l_chain as lc
import model as m
from reads import pairs

EXP = os.path.join(c.HERE, "expected")
SRC = "Chapter 70: the design studios' printed numbers read by name, and a rerun of the book's programs in a separate copy"


def build():
    with open(os.path.join(EXP, "rerun.json"), encoding="utf-8") as fh:
        J = json.load(fh)
    with open(os.path.join(EXP, "reads.json"), encoding="utf-8") as fh:
        P = pairs(json.load(fh))
    b, a, f = J["before"], J["activity_fifteen"]["after"], J["activity_fifteen"]["factor"]
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": c.RET}

    base = f"activity per patient times {f} (250 MBq is a teaching value, c), {J['activity_fifteen']['places']} places corrected"
    put("chain.gap_shift", a["gap4"] - b["gap4"], "min", f"change of the free gap of the one-beam day, {b['gap4']} to {a['gap4']} min; {base}")
    put("chain.gap_relative_change", m.rel(a["gap4"], b["gap4"]), "fraction", f"base: today's gap {b['gap4']} min; {base}")
    put("chain.last_page_numbers_changed", sum(a[k] != b[k] for k in c.LAST), "count", f"of eleven, one per report section as chosen here; {base}")
    put("chain.places_of_the_input", J["activity_fifteen"]["places"], "count", "AT LEAST: nine typings of 250 MBq and two of results of it in the register files, one default inside the program of Chapter 35, found because the staff dose did not move, and three typed results in the studio programs of Chapters 31 and 61, found by a line-by-line comparison; they move no number of the last page")
    v = c.all_values()
    x = v["eob4"] / v["sat4"]
    put("chain.gap_elasticity", -(20 - v["gap4"]) / v["gap4"] * m.minutes_elasticity(x), "-", f"first order, at A/A_sat = {x:.4f}, window 20 min, gap {v['gap4']} min; Chapter 29 yield")
    put("review.pairs_joined_by_a_read", len(P), "count", "of 55 pairs of report sections; a studio opened an output or a helper program of the other Part, so an upper estimate")
    return out


if __name__ == "__main__":
    h = build()
    with open(os.path.join(EXP, "handover.json"), "w", encoding="utf-8", newline=c.NL) as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    print(len(h), "keys written")
