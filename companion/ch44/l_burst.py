"""Lesson f-burst and the chapter puzzle: twenty alarms from one fault."""
import random

import common as c
import burst as b
import model as m
from homayoun.report import Report

A = c.R("alarm")
N, P, G, S, W, Q = (A["burst_n"], A["burst_position"], A["burst_gap_s"], A["service_s"],
                    A["burst_window_s"], A["lam_normal_per_h"])
rng = random.Random(A["seed"])
r = Report()
r.line(f"quiet day: {Q:.0f} alarms per hour, {S:.0f} s each")
r.kv("busy share with alarms", Q * S / 3600, ".4f")
tcycle = 20.146
r.kv("busy share with alarms and the hot-cell cycle", Q * S / 3600 + tcycle / 60, ".4f")
r.kv("mean wait of the M/M/1 formula", m.mm1_wq_s(Q, S), ".2f", "s")
r.kv("mean wait plus service", m.mm1_wq_s(Q, S) + S, ".2f", "s")
r.line()
r.line(f"drill: {N} alarms {G:.0f} s apart; number {P} matters; {W:.0f} s to answer it")
base = b.burst(N, P, G, S)
r.kv("rings at", (P - 1) * G, ".0f", "s")
r.kv("starts to be answered at", (P - 1) * S, ".0f", "s")
r.kv("answered after (from its ringing)", base, ".0f", "s")
r.kv("late by", base - W, ".0f", "s")
r.kv("last alarm of the list finished at", N * S, ".0f", "s")
r.line()
r.line("one change at a time: time from ringing to answer")
rows = [("nothing changed", base),
        ("quiet rate halved (3 per hour)", b.burst(N, P, G, S)),
        ("quiet rate zero", b.burst(N, P, G, S)),
        ("45 s -> 22.5 s", b.burst(N, P, G, S / 2)),
        ("45 s -> 30 s", b.burst(N, P, G, 30.0)),
        ("half as many alarms (number 9 of 10)", b.burst(N // 2, 9, G, S)),
        ("two persons share the list", b.burst(N, P, G, S, servers=2)),
        ("the same alarms over 10 min (30 s apart)", b.burst(N, P, 30.0, S)),
        ("newest first", b.burst(N, P, G, S, "last")),
        ("the important one first", b.burst(N, P, G, S, "priority")),
        ("consequences shown as one line (3 lines, number 3)", b.finish_times([0, G, (P - 1) * G], S)[2] - (P - 1) * G)]
out = {}
for name, v in rows:
    out[name] = v
    r.line(f"  {name:52s} {v:6.1f} s   {'in time' if v <= W else 'late'}")
r.kv("service time at which arrival order is just in time", (W + (P - 1) * G) / P, ".2f", "s")
r.kv("largest position answered in time", max(k for k in range(1, N + 1) if b.burst(N, k, G, S) <= W))
r.kv("random order: share in time", sum(b.burst(N, P, G, S, "random", rng=rng) <= W for _ in range(20000)) / 20000, ".3f")
bg = [b.with_background(N, P, G, S, Q, "arrival", rng) for _ in range(20000)]
r.kv("arrival order with quiet-day alarms mixed in, mean", sum(bg) / len(bg), ".1f", "s")
r.kv("  share late", sum(x > W for x in bg) / len(bg), ".4f")
bg = [b.with_background(N, P, G, S, Q, "priority", rng) for _ in range(20000)]
r.kv("important first with quiet-day alarms, mean", sum(bg) / len(bg), ".1f", "s")
r.kv("  share late", sum(x > W for x in bg) / len(bg), ".4f")
r.line()


def draw(e, only=None):
    f = lambda k: 1 + e * rng.uniform(-1, 1) if only in (None, k) else 1.0
    n = max(2, round(N * f("n")))
    frac = P / N
    p = min(n, max(1, round(frac * f("p") * n)))
    return n, p, G * f("g"), S * f("s"), W * f("w")


r.line("each input moved alone to its two ends, by 10, 25, 50 %, arrival order:")
r.line("answer time minus time available, s")
for k, nm in (("n", "alarms from the fault"), ("p", "place in the list"), ("s", "seconds per alarm"),
              ("g", "gap between alarms"), ("w", "time available")):
    txt = []
    for e in (0.10, 0.25, 0.50):
        v = []
        for sg in (-1, 1):
            n, p, g, s, w = N, P, G, S, W
            if k == "n":
                n = round(N * (1 + sg * e)); p = round(P / N * n)
            if k == "p":
                p = min(N, round(P * (1 + sg * e)))
            if k == "s":
                s = S * (1 + sg * e)
            if k == "g":
                g = G * (1 + sg * e)
            if k == "w":
                w = W * (1 + sg * e)
            v.append(b.burst(n, p, g, s) - w)
        txt.append(f"{v[0]:7.1f} {v[1]:7.1f}")
    r.line(f"  {nm:24s}" + " |".join(txt))
r.line()
M = A["burst_mc_n"]
r.line(f"all five inputs moved together at random, {M} draws each:")
r.line("range    late, arrival order    in time, important first   in time, half the s")
res = {}
for e in (0.10, 0.25, 0.50):
    a = p1 = h = 0
    for _ in range(M):
        n, p, g, s, w = draw(e)
        a += b.burst(n, p, g, s) > w
        p1 += b.burst(n, p, g, s, "priority") <= w
        h += b.burst(n, p, g, s / 2) <= w
    res[e] = (a / M, p1 / M, h / M)
    r.line(f"  {100 * e:3.0f} %      {a / M:.4f}                 {p1 / M:.4f}                         {h / M:.4f}")
r.line()
r.line("lesson example: 8 alarms, 5 s apart, 45 s each:")
r.line("number, rings, starts, finished, ringing to answer")
for k in range(1, 9):
    r.line(f"  {k}: {5 * (k - 1):3d} {45 * (k - 1):4d} {45 * k:4d} {45 * k - 5 * (k - 1):4d}")
r.kv("mean wait before the start of the answer", sum(45 * (k - 1) - 5 * (k - 1) for k in range(1, 9)) / 8, ".1f", "s")
c.publish(burst_base=base, burst_priority=b.burst(N, P, G, S, "priority"), burst_half_s=b.burst(N, P, G, S / 2),
          burst_two=b.burst(N, P, G, S, servers=2), burst_half_n=b.burst(N // 2, 9, G, S))
r.save(c.out("l_burst"))
