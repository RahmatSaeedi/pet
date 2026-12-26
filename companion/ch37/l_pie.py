"""Lessons on the initiating-event list: l_pie (the teaching catalogue, built
top-down from the three safety functions and bottom-up from the systems, and
classified by frequency), l_sfc (single-failure enumeration of a generic
two-train function with a shared support and with separated supports) and
l_ext (experiment and loading errors: the same ramp from two initial states,
and the margin ratios of Chapter 21 scaled by a loading factor).
Frequencies and structures are teaching values (A-720, A-726, A-728)."""
from __future__ import annotations

import itertools
import math

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report

m = c.own


def pie():
    cat = data.reg("ch37.pie_catalogue")
    bins = data.reg("ch37.freq_bins")
    a, d = float(bins["aoo_min_per_a"]), float(bins["dba_min_per_a"])
    r = Report()
    r.line("Teaching catalogue of postulated initiating events")
    r.kv("events in the catalogue", len(cat))
    rows = []
    for cl in ("AOO", "DBA", "DEC"):
        ev = [e for e in cat if m.frequency_class(e["f"], a, d) == cl]
        rows.append([cl, len(ev), sum(e["f"] for e in ev)])
    r.table(["class", "events", "sum of frequencies /a"], rows,
            ["", "d", ".3g"])
    r.line("(class cut-offs: AOO at or above 1e-2 per reactor-year, DBA at or")
    r.line(" above 1e-6, DEC below; teaching bins, A-720)")
    r.line()
    r.line("Events by category and class")
    cats = sorted({e["cat"] for e in cat})
    rows = []
    for k in cats:
        row = [k]
        for cl in ("AOO", "DBA", "DEC"):
            row.append(sum(1 for e in cat if e["cat"] == k and
                           m.frequency_class(e["f"], a, d) == cl))
        row.append(sum(row[1:]))
        rows.append(row)
    r.table(["cat", "AOO", "DBA", "DEC", "all"], rows, ["", "d", "d", "d", "d"])
    r.line()
    r.line("Events by the safety function they challenge")
    rows = []
    for fn, lab in (("RC", "control reactivity"), ("HR", "remove heat"),
                    ("CF", "confine")):
        ev = [e for e in cat if fn in e["fn"].split(",")]
        rows.append([f"{fn} {lab}", len(ev),
                     sum(1 for e in ev if len(e["fn"].split(",")) > 1)])
    r.table(["function", "events", "also challenge another"], rows,
            ["", "d", "d"])
    r.line()
    r.line("Cells of the list: events of each category by function")
    rows = [[k] + [sum(1 for e in cat if e["cat"] == k
                       and fn in e["fn"].split(",")) for fn in ("RC", "HR", "CF")]
            for k in cats]
    r.table(["cat", "RC", "HR", "CF"], rows, ["", "d", "d", "d"])
    r.kv("cells", 3 * len(rows))
    r.kv("empty cells", sum(1 for q in rows for x in q[1:] if x == 0))
    r.line()
    fams = {}
    for e in cat:
        fams.setdefault(e["fam"], []).append(e)
    r.line("Families (one representative event per family is analysed)")
    rows = [[k, len(v), max(x["f"] for x in v), min(x["f"] for x in v)]
            for k, v in sorted(fams.items())]
    r.table(["family", "events", "f max", "f min"], rows,
            ["", "d", ".1e", ".1e"])
    r.line("(f in per reactor-year; the representative must bound every")
    r.line(" member of its family in the consequence that matters)")
    r.save(c.out("l_pie"))


def sfc():
    comp = {}
    for tr in "AB":
        for part in ("pump", "valve", "hx"):
            comp[f"{part}{tr}"] = tr
    # (1) shared support
    sh = dict(comp, bus="S", signal="S")

    def ok_shared(F):
        if "bus" in F or "signal" in F:
            return False
        a = not ({"pumpA", "valveA", "hxA"} & F)
        b = not ({"pumpB", "valveB", "hxB"} & F)
        return a or b

    s1, cuts1 = m.failure_sets(sh, ok_shared, 3)
    # (2) separated supports
    sp = dict(comp, busA="A", sigA="A", busB="B", sigB="B")

    def ok_sep(F):
        a = not ({"pumpA", "valveA", "hxA", "busA", "sigA"} & F)
        b = not ({"pumpB", "valveB", "hxB", "busB", "sigB"} & F)
        return a or b

    s2, cuts2 = m.failure_sets(sp, ok_sep, 3)
    # (3) one train in maintenance: A out, so any single failure of B defeats
    def ok_maint(F):
        return not ({"pumpB", "valveB", "hxB", "busB", "sigB"} & F)

    s3, cuts3 = m.failure_sets({k: v for k, v in sp.items() if v == "B"},
                               ok_maint, 3)
    # (4) common cause of the two pumps (same design) added to (2)
    sp4 = dict(sp, ccf_pumps="CCF")

    def ok_ccf(F):
        if "ccf_pumps" in F:
            return False
        return ok_sep(F)

    s4, cuts4 = m.failure_sets(sp4, ok_ccf, 3)
    r = Report()
    r.line("Single-failure analysis of a generic two-train function")
    r.line("(success: at least one train works; every component may fail)")

    def order_counts(cuts):
        return [sum(1 for x in cuts if len(x) == k) for k in (1, 2, 3)]

    rows = []
    for lab, comps, cuts, singles in (
            ("shared bus and signal", sh, cuts1, s1),
            ("separated supports", sp, cuts2, s2),
            ("separated, train A in maintenance", {k: v for k, v in sp.items()
                                                  if v == "B"}, cuts3, s3),
            ("separated + common cause of the pumps", sp4, cuts4, s4)):
        oc = order_counts(cuts)
        rows.append([lab, len(comps), oc[0], oc[1], oc[2]])
    r.table(["configuration", "components", "order 1", "order 2", "order 3"],
            rows, ["", "d", "d", "d", "d"])
    r.line()
    r.line("Single failures that defeat the function")
    for lab, singles in (("shared supports", s1), ("separated", s2),
                         ("train A in maintenance", s3),
                         ("separated + CCF", s4)):
        r.line(f"  {lab}: {', '.join(singles) if singles else 'none'}")
    r.line()
    r.line("Order-2 cut sets, separated configuration (first 6 of "
           f"{len(cuts2)})")
    for x in cuts2[:6]:
        r.line("  " + " + ".join(x))
    r.line("(minimal cut sets up to order 3; the sets of one train alone are")
    r.line(" never cuts because the other train carries the function)")
    r.save(c.out("l_sfc"))


def ext():
    r = Report()
    r.line("An experiment error as a ramp: same insertion, two initial states")
    P_op = c.P_NOM
    rows = []
    for rd in (0.20, 0.50, 1.00):
        if rd < 0.25:
            # the feedback holds this insertion below the trip level: the
            # run is followed to the new steady power instead
            a = s.ria(rd, 0.5, 6000.0, max_step=2.0)
            assert a.t_trip is None
            assert abs(a.P[-1] / a.at("P", 5000.0) - 1) < 1e-3
            level = a
        else:
            a = s.ria_full(rd, 0.5)
        b = s.ria_full(rd, 0.5, P0=P_op)
        rows.append([rd, a.t_trip or math.nan, a.P.max() / 1e6, b.t_trip,
                     b.P.max() / 1e6])
    r.table(["rho $ in 0.5 s", "1 W: trip s", "peak MW", "10 MW: trip s",
             "peak MW"], rows, [".2f", ".4g", ".4g", ".4g", ".4g"])
    r.line("(every run is followed until the shutdown has acted; shutdown")
    r.line(" definition of the benchmark, trip at 12 MW + 25 ms; nan = the")
    r.line(" trip level is not reached: the run goes to its steady power)")
    r.kv("0.20 $ from 1 W: steady power at the end", level.P[-1] / 1e6, ".2f", "MW")
    j = int(np.argmax(level.P > 0.95 * level.P[-1]))
    r.kv("  95 % of it reached after", level.t[j] / 60, ".0f", "min")
    r.kv("  largest power on the way", level.P.max() / 1e6, ".2f", "MW")
    r.kv("  mean plate and water then",
         f"{level.Tf[-1]:.1f} C, {level.Tc[-1]:.1f} C")
    r.line()
    r.line("Loading error: margin ratios of Chapter 21 scaled by a loading factor")
    h21 = c.handover(21)
    onb, chf1, chf2 = (h21["onb_power_ratio"], h21["chfr_mirshak"],
                       h21["chfr_sudo_kaminaga"])
    r.kv("Chapter 21 ONB power ratio (spec factors)", onb, ".4f")
    r.kv("Chapter 21 CHF ratio, Mirshak", chf1, ".4f")
    r.kv("Chapter 21 CHF ratio, Sudo-Kaminaga", chf2, ".4f")
    mis = data.reg("ch37.misload")
    rows = []
    for lab, f in (("none", 1.0), ("neighbour 1.10", float(mis["radial_neighbour_factor"])),
                   ("local 1.25", float(mis["local_power_factor"])),
                   ("local x neighbour", float(mis["local_power_factor"]) *
                    float(mis["radial_neighbour_factor"]))):
        for ov, ol in ((1.0, "nominal"), (1.2, "12 MW")):
            F = f * ov
            rows.append([lab, ol, F, onb / F, chf1 / F, chf2 / F])
    r.table(["error", "power", "factor", "ONB", "CHFR Mir", "CHFR S-K"],
            rows, ["", "", ".3f", ".3f", ".3f", ".3f"])
    r.line("(ratios fall as 1/factor in this scaling: all else fixed; they are")
    r.line(" model margins of Chapter 21, not criteria, and prove nothing)")
    r.save(c.out("l_ext"))


if __name__ == "__main__":
    pie()
    sfc()
    ext()
