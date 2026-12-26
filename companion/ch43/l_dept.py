"""The running case (puzzle, lessons e1, e2, e3, f1, f2, f3 and the answer page).
Outputs: expected/l_dept_*.txt and diagrams/data/ch43-dept.csv"""
import itertools
import statistics as st

import numpy as np

import common as c
import dept as d
from common import Report
from homayoun.report import write_csv

REP = d.D["technologists"]
MEET = c.data.reg("ch43.corridor_meeting")


def row(p):
    return d.walk(p), d.ncross(p), d.bag_passes(p)


def hand():
    r = Report()
    r.line("two plans by hand: trips x distance (m)")
    rows = []
    for (a, b), n in d.STAFF.items():
        da, db = d.dist(d.A, a, b), d.dist(d.B, a, b)
        rows.append([a + "-" + b, n, da, n * da, db, n * db])
    r.table(["pair", "trips", "dA", "n dA", "dB", "n dB"], rows, ["", ".0f", ".0f", ".0f", ".0f", ".0f"])
    r.kv("trips a day", sum(d.STAFF.values()), ".0f")
    for nm, p in (("A", d.A), ("B", d.B)):
        r.kv(f"plan {nm} = {d.name(p)}: walk", d.walk(p), ".0f", "m/d")
        r.kv("  per technologist", d.walk(p) / REP, ".0f", "m/d")
        r.kv("  patients together", d.walk(p, d.PAT), ".0f", "m/d")
        r.kv("  crossings of routes / bag passes a day", f"{d.ncross(p)} / {d.bag_passes(p):.0f}")
        for x in d.crossings(p):
            r.line("     patient " + "-".join(x[0]) + "  x  bag " + "-".join(x[1]))
    r.save(c.OUT + "l_dept_hand.txt")


def causes():
    r = Report()
    r.line("two swaps, each alone and together (from plan A)")
    rows = []
    for nm, sw in (("none", ()), ("W-K", ("WK",)), ("U-H", ("UH",)), ("both", ("WK", "UH"))):
        p = d.A
        for x in sw:
            p = d.swap(p, x)
        rows.append([nm, d.name(p), *row(p), d.walk(p) - d.walk(d.A)])
    r.table(["swap", "plan", "walk m", "cross", "bag passes", "dwalk"], rows, ["", "", ".0f", "d", ".0f", ".0f"])
    r.line()
    r.line("all fifteen single swaps of plan A")
    rows = sorted([[x, d.name(d.swap(d.A, x)), *row(d.swap(d.A, x))] for x in d.SWAPS], key=lambda t: t[2])
    r.table(["swap", "plan", "walk m", "cross", "bag passes"], rows, ["", "", ".0f", "d", ".0f"])
    r.line()
    r.line("where the change of U-H comes from, pair by pair (m/d)")
    pu = d.swap(d.A, "UH")
    for (a, b), n in d.STAFF.items():
        r.line(f"  {a}-{b}  {n * d.dist(d.A, a, b):5.0f} -> {n * d.dist(pu, a, b):5.0f}")
    r.line()
    r.line("the same four plans when one assumption is changed")
    P = [d.A, d.swap(d.A, "WK"), d.swap(d.A, "UH"), d.B]
    rows = []

    def add(label, trips=d.STAFF, pat=d.PAT, bag=d.BAG, **kw):
        rows.append([label] + [f"{d.walk(p, trips, **kw):.0f}/{d.ncross(p, pat, bag)}" for p in P])
    add("base")
    for k in d.STAFF:
        for f in (0.5, 2.0):
            t = dict(d.STAFF)
            t[k] *= f
            add(f"trips {k[0]}-{k[1]} x {f}", t)
    add("corridor 2 m", cw=2.0)
    add("corridor 8 m", cw=8.0)
    pout = {("E", "R"): 18, ("R", "U"): 18, ("U", "S"): 18, ("S", "V"): 18}
    add("patients leave by east door", pat=pout)
    add("patients back through R", pat={("E", "R"): 18, ("R", "U"): 18, ("U", "S"): 18, ("S", "R"): 18, ("R", "E"): 18})
    add("no waste from hot lab", bag={("U", "W"): 3, ("W", "V"): 1})
    add("also waste from scan rooms", bag={**d.BAG, ("S", "W"): 1})
    add("also waste from reception", bag={**d.BAG, ("R", "W"): 1})
    add("also waste from staff room", bag={**d.BAG, ("K", "W"): 1})
    add("waste leaves by west door", bag={("U", "W"): 3, ("H", "W"): 2, ("W", "E"): 1})
    r.table(["change (walk/crossings)", "A", "W-K", "U-H", "both"], rows, ["", "", "", "", ""])
    r.line()
    r.line("walking under random changes of the five trip counts, corridor width, room pitch and end-door offset")
    r.table(["draw within", "U-H > W-K", "both save", "U-H above 80 %"], robust(), ["", ".4f", ".4f", ".4f"])
    n_u = MEET["passage_s"]
    v = d.BAG[("U", "W")] * 36 * 2 * n_u / (MEET["day_h"] * 3600.0)
    r.kv("meetings at the shared uptake door, any plan: a day / a year", f"{v:.3f} / {v * MEET['days_per_year']:.1f}")
    r.line()
    m0 = [d.meetings_per_day(p, MEET["passage_s"], MEET["day_h"]) for p in P]
    r.line("expected meetings of a bag and a patient on crossing routes")
    for nm, v in zip(("A", "W-K", "U-H", "both"), m0):
        r.kv("  " + nm + " a day / a year", f"{v:.3f} / {v * MEET['days_per_year']:.0f}")
    x = (d.walk(P[1]) - d.walk(P[2]))
    r.kv("walk saved by U-H beyond W-K", x, ".0f", "m/d")
    r.kv("  per crossing", x / (d.ncross(P[2]) - d.ncross(P[1])), ".1f", "m")
    r.kv("  per bag pass", x / (d.bag_passes(P[2]) - d.bag_passes(P[1])), ".1f", "m")
    t = d.walk(d.A) - d.walk(d.B)
    r.kv("walk A - B", t, ".0f", "m/d")
    r.kv("  per technologist, minutes at 1.2 m/s", t / REP / 1.2 / 60, ".2f", "min")
    r.save(c.OUT + "l_dept_causes.txt")


def robust(n=20000, seed=43):
    """Share of random draws in which each statement about walking holds."""
    rng = np.random.default_rng(seed)
    P = [d.A, d.swap(d.A, "WK"), d.swap(d.A, "UH"), d.B]
    out = []
    for h in (0.10, 0.25, 0.50):
        z = rng.uniform(1 - h, 1 + h, (n, len(d.STAFF) + 2))
        w = []
        for p in P:
            s = np.zeros(n)
            for k, ((a, b), t) in enumerate(d.STAFF.items()):
                along = abs(p[a] % 3 - p[b] % 3) * d.PITCH * z[:, -1]
                across = d.CW * z[:, -2] if (p[a] < 3) != (p[b] < 3) else 0.0
                s += t * z[:, k] * (along + across)
            w.append(s)
        a, wk, uh, both = w
        out.append([f"{100 * h:.0f} %", float((a - uh > a - wk).mean()), float(((a > uh) & (a > wk)).mean()),
                    float((a - uh > 0.8 * (a - both)).mean())])
    return out


def search():
    r = Report()
    pl = [(d.walk(p), d.ncross(p), d.name(p)) for p in d.all_plans()]
    pl.sort()
    w = [x[0] for x in pl]
    r.kv("plans", len(pl), "d")
    r.kv("walk: shortest / median / longest", f"{w[0]:.0f} / {st.median(w):.0f} / {w[-1]:.0f}")
    best = [x for x in pl if x[0] == w[0]]
    r.kv("plans with the shortest walk", len(best), "d")
    cnt = {}
    for x in best:
        cnt[x[1]] = cnt.get(x[1], 0) + 1
    r.kv("  their crossings: count", "  ".join(f"{k}:{v}" for k, v in sorted(cnt.items())))
    r.kv("  shortest and no crossing", "  ".join(x[2] for x in best if x[1] == 0))
    allc = {}
    for x in pl:
        allc.setdefault(x[1], []).append(x[0])
    r.line("crossings, plans, shortest and longest walk")
    r.table(["cross", "plans", "min m", "max m"], [[k, len(v), min(v), max(v)] for k, v in sorted(allc.items())],
            ["d", "d", ".0f", ".0f"])
    r.kv("shorter than B", sum(x < d.walk(d.B) for x in w), "d")
    r.kv("shorter than A", sum(x < d.walk(d.A) for x in w), "d")
    r.kv("shortest among reception first by the west door, waste by the east door",
         min(x[0] for x in pl if d.plan(x[2])["R"] % 3 == 0 and d.plan(x[2])["W"] % 3 == 2), ".0f")
    r.line()
    r.line("descent by swaps from A (best swap each time, walk only)")
    p, k = dict(d.A), 0
    while True:
        q = min((d.swap(p, x) for x in d.SWAPS), key=d.walk)
        if d.walk(q) >= d.walk(p):
            break
        p, k = q, k + 1
        r.line(f"  {k}: {d.name(p)}  {d.walk(p):.0f} m  crossings {d.ncross(p)}")
    ends = {}
    for q in d.all_plans():
        while True:
            z = min((d.swap(q, x) for x in d.SWAPS), key=d.walk)
            if d.walk(z) >= d.walk(q):
                break
            q = z
        ends[d.walk(q)] = ends.get(d.walk(q), 0) + 1
    r.kv("descent from every plan ends at", "  ".join(f"{k:.0f}:{v}" for k, v in sorted(ends.items())))
    q = d.swap(d.B, "HW")
    r.kv("plan B with H and W swapped", f"{d.name(q)} {d.walk(q):.0f} m, crossings {d.ncross(q)}")
    r.save(c.OUT + "l_dept_search.txt")
    seen = {}
    for a, b, _ in pl:
        seen[(a, b)] = seen.get((a, b), 0) + 1
    write_csv("diagrams/data/ch43-dept.csv", ["walk", "cross", "n"], [[a, b, n] for (a, b), n in sorted(seen.items())], ".6g")


if __name__ == "__main__":
    hand()
    causes()
    search()
