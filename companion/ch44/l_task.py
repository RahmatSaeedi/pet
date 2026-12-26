"""Lesson c-task: hierarchical task analysis of a generic hot-cell workstation
cycle, with Fitts and Hick times and a channel timeline."""
import math

import common as c
import model as m
from homayoun.report import Report

T = c.R("task_times")
a, b, hb, kf, win = T["fitts_a_s"], T["fitts_b_s"], T["hick_b_s"], T["manip_factor"], T["window_s"]
r = Report()
# leaves: (name, kind, params)  kind F = pointing move D,W (m), H = choice among n, X = fixed s
leaves = [
    ("1.1 read assay value", "H", 4),
    ("1.2 reach port handle", "F", (0.50, 0.04)),
    ("1.3 open port", "X", 6.0),
    ("2.1 grasp item (manip)", "FM", (0.40, 0.03)),
    ("2.2 move item to assay", "FM", (0.60, 0.05)),
    ("2.3 check through window", "X", 5.0),
    ("3.1 press confirm", "F", (0.35, 0.02)),
    ("3.2 enter log line", "H", 6),
]
tot = 0.0
r.line("leaf                       kind  time s")
rows = []
for name, kind, par in leaves:
    if kind == "F":
        t = m.fitts(par[0], par[1], a, b)
    elif kind == "FM":
        t = kf * m.fitts(par[0], par[1], a, b)
    elif kind == "H":
        t = a + m.hick(par, hb)
    else:
        t = par
    rows.append((name, kind, t))
    tot += t
    r.line(f"{name:<26} {kind:<3} {t:8.3f}")
r.line()
r.kv("sum of leaf times", tot, ".3f", "s")
r.kv("available per cycle", win, ".0f", "s")
r.kv("utilisation", tot / win, ".4f")
r.line()
r.line("Fitts index of difficulty, bits (D/W+1):")
for D, W in ((0.50, 0.04), (0.50, 0.02), (1.00, 0.04), (0.25, 0.04)):
    r.line(f"  D={D:4.2f} W={W:4.2f}  ID={math.log2(D / W + 1):.3f}  T={m.fitts(D, W, a, b):.3f} s")
r.line()
r.line("Hick time for n alternatives (bits = log2(n+1)):")
for n in (2, 4, 8, 16):
    r.line(f"  n={n:2d}  bits={math.log2(n + 1):.3f}  T={m.hick(n, hb):.3f} s")
# timeline: two operators' channels in one-minute bins over a 10 min window
r.line()
r.line("invented scenario, 10 events, 2 operators: channel-min per min (V, M):")
events = [(0, 1.0, "V"), (0.5, 1.5, "M"), (1.5, 2.0, "M"), (1.5, 1.0, "V"), (3.0, 2.0, "M"),
          (3.5, 1.5, "V"), (4.0, 1.0, "V"), (5.0, 2.0, "M"), (5.5, 1.0, "V"), (6.5, 1.0, "V")]
peak = 0
for mi in range(8):
    v = sum(max(0.0, min(e[0] + e[1], mi + 1) - max(e[0], mi)) for e in events if e[2] == "V")
    mm = sum(max(0.0, min(e[0] + e[1], mi + 1) - max(e[0], mi)) for e in events if e[2] == "M")
    peak = max(peak, v, mm)
    r.line(f"  minute {mi}: V {v:4.2f}  M {mm:4.2f}")
r.kv("peak single-channel demand", peak, ".2f")
c.publish(task_sum_s=tot, task_util=tot / win)
r.save(c.out("l_task"))
