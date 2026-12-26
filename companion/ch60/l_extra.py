r"""Numbers of the text that no older lesson program prints: the day played by hand, Erlang C, common cause,
corridor shared by two routes, activity walked, the balance of the two-room example.  Raw strings only."""
import json
import math
import os

import numpy as np

import common as c
import fastday as f
import model as m
from homayoun.report import ROOT

P0 = c.base_params()
HOLD = P0["prep"] + P0["inject"] + P0["uptake"] + P0["clean"]
SLOT, NS = P0["interval"], P0["n_scanners"]
OUT = {}


def by_hand(late, rooms=4, n=18, gap=22.5):
    """Everything on plan (45 min in the scan room) except the lateness given per patient (1-based), minutes."""
    room, scn, rows = [0.0] * rooms, [0.0] * NS, []
    order = sorted(range(1, n + 1), key=lambda i: ((i - 1) * gap + late.get(i, 0.0), i))
    for i in order:
        arr = (i - 1) * gap + late.get(i, 0.0)
        r = min(range(rooms), key=lambda j: (max(room[j], arr), j))
        start = max(arr, room[r])
        ready = start + P0["prep"] + P0["inject"] + P0["uptake"]
        s = min(range(NS), key=lambda j: (max(scn[j], ready), j))
        scan = max(ready, scn[s])
        scn[s] = scan + SLOT
        room[r] = scan + P0["clean"]
        rows.append([i, arr, r + 1, start, start - arr, ready, scan, scan - ready, room[r]])
    return rows


def shared_once(xy, ref, other):
    """Metres of route ref on which route other lies; a stretch that other walks twice counts once."""
    tot = 0.0
    for s in m._legs(xy, ref):
        iv = []
        for t in m._legs(xy, other):
            for i in (0, 1):
                if s[0][i] == s[1][i] == t[0][i] == t[1][i]:
                    a0, a1 = sorted((s[0][1 - i], s[1][1 - i])); b0, b1 = sorted((t[0][1 - i], t[1][1 - i]))
                    if min(a1, b1) > max(a0, b0):
                        iv.append((max(a0, b0), min(a1, b1)))
        end = -1e9
        for p, q in sorted(iv):
            tot += max(0.0, q - max(p, end)); end = max(end, q)
    return tot


if __name__ == "__main__":
    r = c.Report()
    r.line("a day by hand: four rooms, only patient 2 is 10 min late (minutes after 7:40)")
    rows = by_hand({2: 10.0})
    r.table(["pat", "comes", "room", "in", "wait", "ready", "scan", "wait s", "room free"], rows,
            ["d", ".1f", "d", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    OUT["hand"] = rows
    OUT["hand5"] = by_hand({2: 10.0}, rooms=5)
    r.kv("patients who waited for a room, 4 rooms", sum(x[4] > 1e-9 for x in rows), "d")
    r.kv("patients who waited for a room, 5 rooms", sum(x[4] > 1e-9 for x in OUT["hand5"]), "d")
    r.kv("same, 4 rooms, everybody on time", sum(x[4] > 1e-9 for x in by_hand({})), "d")
    r.kv("same, patient 2 two minutes late", sum(x[4] > 1e-9 for x in by_hand({2: 2.0})), "d")
    r.kv("same, patient 2 twenty minutes late", sum(x[4] > 1e-9 for x in by_hand({2: 20.0})), "d")
    r.line()

    # ---- one real drawn day, the same way as the lesson
    d = f.days(P0, 4, 3, int(c.DES["seed"]))
    OUT["day0"] = [[float(x) for x in np.nan_to_num(d[k][0], nan=-1, posinf=-1)] for k in ("wait", "late", "start", "scan", "dur")]
    r.kv("first three drawn days, patients waiting", " ".join(str(int((np.nan_to_num(d["wait"][i]) > 1e-9).sum())) for i in range(3)))
    r.line()

    # ---- Erlang C beside Erlang B; check by simulation of the queue
    a = NS / SLOT * HOLD
    rows = []
    rng = np.random.default_rng(60)
    n = 1000000
    gaps, ex = rng.exponential(SLOT / NS, n).cumsum(), rng.exponential(HOLD, n)
    for k in (4, 5, 6, 7, 8, 9):
        sim = []
        for h in (ex, np.full(n, HOLD)):
            free, w = [0.0] * k, np.empty(n)
            import heapq
            for i in range(n):
                t0 = heapq.heappop(free); st = max(t0, gaps[i]); w[i] = st - gaps[i]; heapq.heappush(free, st + h[i])
            bm = (w > 1e-9).reshape(40, -1).mean(1); wm = w.reshape(40, -1).mean(1)
            sim += [(w > 1e-9).mean(), bm.std(ddof=1) / math.sqrt(40), w.mean(), wm.std(ddof=1) / math.sqrt(40)]
        rows.append([k, m.erlang_b(a, k), m.erlang_c(a, k), sim[0], sim[1], m.erlang_c_wait(a, k, HOLD), sim[2], sim[3], sim[4], sim[6]])
    r.line("random arrivals, a = %.4f; C and mean wait, min; fix = fixed stay" % a)
    r.table(["rooms", "B", "C", "C sim", "se", "wait", "sim", "se", "C fix", "w fix"], rows,
            ["d", ".4f", ".4f", ".4f", ".4f", ".2f", ".2f", ".2f", ".3f", ".2f"])
    OUT["erlang"] = [[float(y) for y in x] for x in rows]
    r.kv("arrivals per row", n, "d")
    r.line()

    # ---- common cause
    R = c.REL
    up = m.avail_renewal(R["failures_per_year"], R["mttr_days"], R["pm_per_year"], R["pm_days"])
    q_plan = R["pm_per_year"] * R["pm_days"] / 365.0
    q_fail = 1 - up - q_plan
    npd, absorb = P0["n_per_scanner"], R["overtime_h"] * 60 / SLOT
    rows = []
    for beta in (0.0, 0.05, c.PUZ["common_beta"], 0.2):
        b, o, z = m.two_with_common(q_plan, q_fail, beta)
        rows.append([beta, b, o, z, 365 * z, 250 * (o * (npd - absorb) + z * NS * npd)])
    r.line(f"two scanners, planned {q_plan:.5f}, failure {q_fail:.5f} of the year; common share beta")
    r.table(["beta", "both up", "one up", "none", "none d/a", "lost/a"], rows, [".2f", ".4f", ".4f", ".5f", ".2f", ".1f"])
    OUT["common"] = rows
    r.kv("days per year with one scanner", 365 * rows[0][2], ".1f")
    r.line()

    # ---- corridors
    ups, scs = ["uptake1", "uptake2", "uptake3", "uptake4"], ["scan1", "scan2"]
    for name, key in (("A", "A_xy"), ("B", "B_xy")):
        xy = c.LAY[key]
        hot = [[k, "wc", s, "recovery", "exit"] for k in ups for s in scs]
        cold = [["reception", "prep", k] for k in ups]
        v = float(np.mean([m.shared_way(xy, h, q) for h in hot for q in cold]))
        lh = float(np.mean([m.route_length(xy, h) for h in hot])); ls = float(np.mean([m.route_length(xy, ["hotlab", k]) for k in ups]))
        r.kv(f"layout {name}: hot way shared with cold way", v, ".1f", "m")
        r.kv(f"layout {name}: same, a stretch counted once", float(np.mean([shared_once(xy, q, h) for h in hot for q in cold])), ".1f", "m")
        ws = float(np.mean([shared_once(xy, ["hotlab", k], h) for h in hot for k in ups]))
        r.kv(f"layout {name}: syringe way shared with hot way", ws, ".1f", "m")
        r.kv(f"layout {name}: patient way, per day", lh * 17.1, ".0f", "m")
        r.kv(f"layout {name}: GBq m per day, patients", lh * 17.1 * 0.250 * 0.5 ** (60 / c.HL_F18_MIN), ".0f")
        r.kv(f"layout {name}: GBq m per day, syringes", ls * 17.1 * 0.250, ".0f")
        OUT["way" + name] = [v, lh, ls, ws]
    r.line()
    v = m.erlang_b(1.0, 2)
    r.kv("two rooms, a = 1: B, C", f"{v:.4f}, {m.erlang_c(1.0, 2):.4f}")
    c.save(r, "l_extra")
    with open(os.path.join(ROOT, "companion", "ch60", "expected", "l_extra.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(OUT, fh, ensure_ascii=False, indent=1)
    print(r.text())
