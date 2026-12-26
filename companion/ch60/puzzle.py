r"""The puzzle of Chapter 60.  A plan with four rooms: on paper, with everybody on time, nobody waits.  How many
wait on a real day, and which ONE change lowers that number most: everybody on time, a scanner that acquires twice
as fast (same timetable), one more room, or five minutes more between two appointments?
Counted: patients who find no free room when they come.  Then every assumed input is moved alone and together, and
the form of the model is changed.  Output: expected/puzzle.txt, puzzle.json, diagrams/data/ch60-*.csv."""
import json
import math
import os

import numpy as np

import common as c
import fastday as f
import model as m
from homayoun.report import ROOT, write_csv

ND, SEED = int(c.DES["n_days"]), int(c.DES["seed"])
Z = c.PUZ
KEYS = ("acq", "overhead", "prep", "inject", "clean", "uptake", "lateness_sd", "overhead_cv", "acq_cv", "no_show")
CHANGES = ("base", "ontime", "fast", "room", "slow")
OUT = {}


def params(fac=None, ns=None):
    """Inputs moved by factors; the timetable follows: interval = mean scan-room time, whole slots per day."""
    P = c.base_params()
    if ns:
        P["n_scanners"] = ns
    for k, v in (fac or {}).items():
        P[k] = P[k] * v
    P["interval"] = P["acq"] + P["overhead"]
    P["n_per_scanner"] = int(math.floor(c.DAY_H * 60 * c.AVAIL / P["interval"] + 1e-9))
    return P


def hold(P):
    return P["prep"] + P["inject"] + P["uptake"] + P["clean"]


def mean_rooms(P):
    return P["n_scanners"] / P["interval"] * hold(P)


def plan_rooms(P):
    """Rooms the timetable needs when everybody is on time."""
    s, n = P["interval"], P["n_scanners"]
    return m.peak_concurrent([k * s + j * s / n for j in range(n) for k in range(P["n_per_scanner"])], hold(P))


def five(P, nd, seed, form=""):
    """Waiting patients per day: as drawn, and with each of the four changes."""
    R = plan_rooms(P)
    case = {"base": (P, R), "ontime": ({**P, "lateness_sd": 0.0}, R), "fast": ({**P, "acq": P["acq"] * Z["acq_factor"]}, R),
            "room": (P, R + 1), "slow": ({**P, "interval": P["interval"] + Z["interval_add_min"]}, R)}
    return R, {k: f.summary(p, r, nd, seed, form) for k, (p, r) in case.items()}


def filled(P):
    """The faster scanner with a timetable that uses it: shorter slot, more patients, same day."""
    Q = {**P, "acq": P["acq"] * Z["acq_factor"]}
    Q["interval"] = Q["acq"] + Q["overhead"]
    Q["n_per_scanner"] = int(math.floor(c.DAY_H * 60 * c.AVAIL / Q["interval"] + 1e-9))
    return Q


def gap(P, rooms):
    """Free minutes of one room between two of its patients: g = c * Delta - W."""
    return rooms * P["interval"] / P["n_scanners"] - hold(P)


def compare(tab, a, b):
    """Shares (%) of the plans in which a waits less than, as much as, more than b."""
    x, y = np.array([t[a] for t in tab]), np.array([t[b] for t in tab])
    return [100 * float(q.mean()) for q in (x < y - 1e-12, np.abs(x - y) <= 1e-12, x > y + 1e-12)]


if __name__ == "__main__":
    r = c.Report()
    P0 = params()
    LD = int(Z["long_days"])
    r.kv("mean rooms in the full hours", mean_rooms(P0), ".3f")
    r.kv("rooms of the timetable, all on time", plan_rooms(P0), "d")
    r.line()
    R0, a = five(P0, LD, SEED)
    a["both"] = f.summary({**P0, "lateness_sd": 0.0, "acq": P0["acq"] * Z["acq_factor"]}, R0, LD, SEED)
    PF = filled(P0)
    a["filled4"], a["filled6"] = f.summary(PF, R0, LD, SEED), f.summary(PF, R0 + 2, LD, SEED)
    a["noshow0"] = f.summary({**P0, "no_show": 0.0}, R0, LD, SEED)
    r.line(f"plan with {R0} rooms, {LD} days, seed {SEED}; patients without a free room")
    r.table(["case", "per day", "se", "days %", ">5 min", "min each", "min/day"],
            [[k, v["n"], v["se"], 100 * v["days"], v["n5"], v["mean_of_waiters"], v["minutes"]] for k, v in a.items()],
            ["s", ".3f", ".3f", ".1f", ".3f", ".1f", ".1f"])
    r.line("both: on time and faster scanner; filled: slot %.0f min, %d patients per scanner" % (PF["interval"], PF["n_per_scanner"]))
    r.kv("filled: mean rooms, patients who come", f"{mean_rooms(PF):.2f}, {2 * PF['n_per_scanner'] * (1 - c.CANCEL):.1f}")
    r.kv("free minutes of a room, 4 and 5 rooms", f"{gap(P0, 4):.1f}, {gap(P0, 5):.1f}")
    d = f.days(P0, 4, LD, SEED)
    OUT["scatter"] = [float(d["late"][d["came"]].mean()), float(d["late"][d["came"]].std()), float(d["dur"].std())]
    r.kv("lateness: mean, sd; scan room: sd", "%.2f, %.2f, %.2f" % tuple(OUT["scatter"]), unit="min")
    OUT["answer"] = a
    r.line()
    r.line("rooms, base inputs")
    rows = []
    for R in (3, 4, 5, 6, 7):
        v = f.summary(P0, R, LD, SEED)
        rows.append([R, v["n"], v["se"], 100 * v["days"], v["n5"], v["mean_of_waiters"], 250 * v["n"]])
    r.table(["rooms", "per day", "se", "days %", ">5 min/d", "min each", "per year"], rows, ["d", ".4f", ".4f", ".2f", ".4f", ".1f", ".1f"])
    r.kv("days per row", LD, "d")
    OUT["rooms"] = [[float(y) for y in x] for x in rows]

    # ---- the cause: scatter switched off piece by piece (four rooms)
    r.line()
    r.line("four rooms: which scatter makes the wait")
    off_l, off_s = dict(lateness_sd=0.0), dict(overhead_cv=0.0, acq_cv=0.0)
    rows = []
    for lab, kw in (("both", {}), ("only late patients", off_s), ("only scan-room time", off_l), ("none", {**off_l, **off_s})):
        rows.append([lab] + [f.summary({**P0, **kw}, R, LD, SEED)["n"] for R in (4, 5, 6)])
    r.table(["scatter", "4 rooms", "5 rooms", "6 rooms"], rows, ["s", ".3f", ".4f", ".4f"])
    OUT["cause"] = rows
    # who waits: the late ones or others?
    d = f.days(P0, 4, LD, SEED)
    w, l = d["wait"], d["late"]
    waiting = np.nan_to_num(w, nan=0) > 1e-9
    OUT["ontime_share"] = float((l[waiting] < 1e-9).mean())
    OUT["ontime_all"] = float((l[d["came"]] < 1e-9).mean())
    r.kv("of those who wait, came on time", 100 * OUT["ontime_share"], ".1f", "%")
    r.kv("of all who came, came on time", 100 * OUT["ontime_all"], ".1f", "%")
    # mean rooms really full in the busy middle (first patient's scan to last planned arrival)
    d6 = f.days(P0, 6, LD, SEED)
    lo, hi = 0.0, (P0["n_per_scanner"] - 1) * P0["interval"] + P0["interval"] / 2 - 80.0
    ov = np.clip(np.minimum(np.where(d6["came"], d6["scan"] + P0["clean"], -1e9), hi) - np.maximum(np.where(d6["came"], d6["start"], 1e9), lo), 0, None)
    OUT["mean_real"] = float(ov.sum(1).mean() / (hi - lo))
    OUT["stay_real"] = float(np.mean(d6["scan"][d6["came"]] - d6["start"][d6["came"]]) + P0["clean"])
    r.kv("rooms full in the full hours, simulated", OUT["mean_real"], ".3f")
    r.kv("mean stay in the room, simulated", OUT["stay_real"], ".2f", "min")

    # ---- one input at a time
    r.line()
    r.line("one input alone: rooms of the plan, then waiting per day in the five cases")
    rows = []
    for k in KEYS:
        for x in (0.5, 0.75, 0.9, 1.1, 1.25, 1.5):
            P = params({k: x})
            R, v = five(P, ND, SEED)
            rows.append([k, x, R, mean_rooms(P) / R] + [v[y]["n"] for y in CHANGES])
    r.table(["input", "x", "plan", "fill"] + list(CHANGES), rows, ["s", ".2f", "d", ".2f"] + [".2f"] * 5)
    OUT["alone"] = rows

    # ---- all together: every plan has its own days (seed per plan); only plans in which somebody waits can tell
    r.line()
    NR, RD = int(Z["n_random"]), int(Z["random_days"])
    r.line("all ten inputs together, random plans, every plan with its own days")
    r.kv("plans per range; days per plan; seed", f"{NR}; {RD}; {int(Z['seed'])}")
    rows, allp = [], []
    rng = np.random.default_rng(int(Z["seed"]))
    for span in (0.10, 0.25, 0.50):
        tab = []
        for i in range(NR):
            P = params({k: rng.uniform(1 - span, 1 + span) for k in KEYS})
            R, v = five(P, RD, (int(Z["seed"]), int(100 * span), i))
            tab.append([mean_rooms(P) / R] + [v[y]["n"] for y in CHANGES] + [v[y]["minutes"] for y in CHANGES])
        can = [t for t in tab if t[1] > 1]
        rows.append([f"{100 * span:.0f} %", 100 * len(can) / NR] + compare(can, 4, 2) + compare(can, 4, 3) + compare(can, 4, 5)
                    + [100 * float(np.mean([t[4] <= 0.5 * t[1] for t in can]))])
        allp += tab
    r.line("can: plans with more than one waiting patient a day; below: shares of these, %")
    r.line("< = > : with the room fewer, as many, more wait than with the other")
    for q in rows:
        r.kv(f"{q[0]}: can", q[1], ".1f", "%")
        r.kv("   against on time    < = >", "%.1f  %.1f  %.1f" % tuple(q[2:5]))
        r.kv("   against faster     < = >", "%.1f  %.1f  %.1f" % tuple(q[5:8]))
        r.kv("   against 5 min more < = >", "%.1f  %.1f  %.1f" % tuple(q[8:11]))
        r.kv("   at least halved by the room", q[11], ".1f", "%")
    OUT["random"] = rows
    b = np.array(allp)
    r.line("all plans above, sorted by fill = mean rooms / rooms of the plan")
    fr = []
    for lo, hi in ((0, 0.8), (0.8, 0.85), (0.85, 0.9), (0.9, 0.95), (0.95, 1.001)):
        q = (b[:, 0] >= lo) & (b[:, 0] < hi)
        fr.append([f"{lo:.2f}-{hi:.2f}", int(q.sum()), 100 * float((b[q, 1] > 1).mean()), float(np.median(b[q, 1])), float(np.median(b[q, 4]))])
    r.table(["fill", "plans", "> 1 waits %", "median plan", "median +1"], fr, ["s", "d", ".1f", ".2f", ".3f"])
    OUT["fill"] = fr
    sel = b[::6]
    OUT["drawn"] = len(sel)
    write_csv("diagrams/data/ch60-scatter.csv", ["fill", "base", "room"], [[f"{100 * x[0]:.2f}", f"{x[1]:.3f}", f"{x[4]:.3f}"] for x in sel])

    # ---- the form of the model
    r.line()
    NF = int(Z["n_forms"])
    r.line(f"the form changed: base inputs, {LD} days; then {NF} random plans (+-25 %),")
    r.line(f"{RD} own days each")
    r.line("shares (%) of the plans with > 1 waiting; min: room < fast in minutes waited")
    names = {"": "as in the chapter", "early": "early or late", "longtail": "a few very late", "expo": "scan exponential",
             "double": "1 scan in 20 doubled", "own": "own scanner", "release": "waits outside the room", "random": "no timetable",
             "clinic": "lateness of a clinic", "mayo": "scan scatter, centre", "mayoacq": "same, acq. only",
             "both": "both published", "bothacq": "both, acq. only"}
    rows = []
    for fi, (fm, lab) in enumerate(names.items()):
        R, v = five(P0, LD, SEED, fm)
        rng = np.random.default_rng(int(Z["seed"]) + 7)
        tab = []
        for i in range(NF):
            P = params({k: rng.uniform(0.75, 1.25) for k in KEYS})
            R_, u = five(P, RD, (int(Z["seed"]), 1000 + fi, i), fm)
            tab.append([0] + [u[y]["n"] for y in CHANGES] + [u[y]["minutes"] for y in CHANGES])
        can = [t for t in tab if t[1] > 1]
        rows.append([lab] + [v[y]["n"] for y in CHANGES] + [compare(can, 4, 2)[0], compare(can, 4, 3)[0], compare(can, 9, 8)[0], len(can)])
    r.table(["form"] + list(CHANGES) + ["<ont", "<fast", "min", "can"], rows, ["s"] + [".2f"] * 5 + [".0f", ".0f", ".0f", "d"])
    OUT["forms"] = rows
    r.line()
    r.line("the published scatter: patients waiting per day against the number of rooms")
    rows = [[names[fm]] + [f.summary(P0, R, LD, SEED, fm)["n"] for R in (4, 5, 6, 7)] for fm in ("", "clinic", "mayo", "mayoacq", "both", "bothacq")]
    r.table(["form", "4", "5", "6", "7"], rows, ["s", ".2f", ".3f", ".4f", ".4f"])
    OUT["published"] = rows
    # other numbers of scanners
    r.line()
    rows = []
    for ns in (1, 2, 3, 4, 8):
        P = params(ns=ns)
        R, v = five(P, LD if ns < 8 else ND, SEED)
        rows.append([ns, R, gap(P, R + 1)] + [v[y]["n"] for y in CHANGES])
    r.table(["scanners", "plan", "gap +1"] + list(CHANGES), rows, ["d", "d", ".1f"] + [".2f"] * 5)
    OUT["scanners"] = rows
    c.save(r, "puzzle")
    with open(os.path.join(ROOT, "companion", "ch60", "expected", "puzzle.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(OUT, fh, ensure_ascii=False, indent=1)
    print(r.text())
