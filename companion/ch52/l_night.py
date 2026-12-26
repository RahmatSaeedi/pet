"""Running case: the ten loads, their sums, the diesel, all at once and in steps."""
import math

import numpy as np

import common as c
import model as m
import night as n
from homayoun.report import Report, write_csv

r = Report()
L = n.ten()
r.table(["load", "conn", "df", "pf", "P", "Q"], [[x["id"], x["P_kW"], x["df"], x["pf"], x["P"], x["Q"]] for x in L],
        ["s", ".1f", ".2f", ".2f", ".1f", ".2f"])
P, Q, S, conn = n.totals()
r.kv("sum P / Q / S", f"{P:.1f} kW / {Q:.1f} kvar / {S:.1f} kVA")
r.kv("sum of each kVA", sum(x["P"] / x["pf"] for x in L), ".1f", "kVA")
r.kv("connected", conn, ".1f", "kW")
r.kv("need from kW, from kVA", f"{P * 1.1 / .8:.1f} / {S * 1.1:.1f} kVA")
r.kv("diesel", f"{n.S_G:.0f} kVA, {n.P_G:.0f} kW, stored {n.E0:.0f} kJ")
r.kv("line current of all, 400 V", S * 1e3 / m.SQRT3 / 400, ".1f", "A")
r.line()
G = n.groups()
r.table(["group", "start kW", "run kW", "start kVA"], [[k, v[0], v[2], v[3]] for k, v in G.items()], ["s", ".1f", ".1f", ".1f"])
Sst = sum(v[3] for v in G.values())
r.kv("start kVA of three motors together", Sst, ".1f", "kVA")
r.kv("dip: one fan / pump / all three", " / ".join(f"{n.dip(x) * 100:.1f}" for x in (G['fan_exhaust'][3], G['cyc_cooling'][3], Sst)), "", "%")
mot = sum(G[g][0] for g in n.MOTORS)
rest = sum(v[0] for v in G.values()) - mot
r.kv("three motors: kW at full voltage, at the dipped voltage", f"{mot:.1f}, {mot * (1 - n.dip(Sst)) ** 2:.1f}")
r.kv("other loads", rest, ".1f", "kW")
r.kv("kW at once, full voltage", sum(v[0] for v in G.values()), ".1f", "kW")
r.kv("kW at once, first instant", sum(v[0] * ((1 - n.dip(Sst)) ** 2 if v[3] else 1) for v in G.values()), ".1f", "kW")
r.kv("running kW of all groups", sum(v[2] for v in G.values()), ".1f", "kW")
r.line()
o = n.simulate(n.at_once())
r.line("all at once")
for t in (0.1, 0.2, 0.5, 1.0):
    r.kv(f"  f at {t} s", o[np.searchsorted(o[:, 0], t), 1], ".1f", "Hz")
r.kv("  end of run", f"{o[-1, 0]:.2f} s at {o[-1, 1]:.1f} Hz")
i1 = np.searchsorted(o[:, 0], .1)
r.kv("  by hand, engine from zero, 0.1 s", 50 * math.sqrt(1 - o[0, 4] * .1 / n.E0), ".2f", "Hz")
r.kv("  mean load, mean engine power to the end", f"{o[:, 4].mean():.0f}, {o[:, 2].mean():.0f} kW; energy {(o[:, 4] - o[:, 2]).mean() * o[-1, 0]:.0f} kJ")
r.kv("  time to 40 Hz", o[np.nonzero(o[:, 1] < 40)[0][0], 0], ".2f", "s")
write_csv("diagrams/data/ch52-stall.csv", ["t", "f", "pm", "lim", "load"], [list(x) for x in o[::10]] + [list(o[-1])])
s = n.simulate(n.in_steps(), t_end=120.0)
r.line("in steps")
rows = []
ts = [x[0] for x in n.in_steps()] + [120.0]
for (t0, g), t1 in zip(n.in_steps(), ts[1:]):
    q = s[(s[:, 0] >= t0) & (s[:, 0] < t1)]
    rows.append([g, t0, G[g][0], q[:, 1].min(), q[-1 if t1 < 100 else np.argmin(abs(q[:, 0] - t0 - 5)), 1]])
r.table(["group", "t s", "kW", "lowest Hz", "Hz after 5 s"], rows, ["s", ".0f", ".1f", ".2f", ".2f"])
r.kv("  highest Hz", s[:, 1].max(), ".2f")
r.kv("  settled within 0.05 Hz at", n.settled(s), ".1f", "s")
r.kv("  end of run, 120 s", s[-1, 1], ".3f", "Hz")
r.kv("  carried", s[-1, 4], ".1f", "kW")
q = s[(s[:, 0] >= 9) & (s[:, 0] <= 80)]
write_csv("diagrams/data/ch52-seq.csv", ["t", "f", "pm", "load"], [[x[0], x[1], x[2], x[4]] for x in q[::25]])
r.line()
r.line("one step by hand: exhaust fan")
E = n.E0
for t in (0.1, 0.2, 0.3):
    r.kv(f"  no engine help, {t} s", 50 * math.sqrt((E - G['fan_exhaust'][0] * t) / E), ".2f", "Hz")
one = n.simulate([(0.0, "fan_exhaust")], t_end=30)
k = np.argmin(one[:, 1])
r.kv("  model: lowest", f"{one[k, 1]:.2f} Hz at {one[k, 0]:.2f} s")
r.kv("  engine highest; fan at 0", f"{one[:, 2].max():.1f}; {one[0, 4]:.1f} kW")
for nm, kw in (("no dip, no engine", dict(no_dip=True, engine=False)), ("dip only", dict(engine=False)), ("engine only", dict(no_dip=True)), ("both", {})):
    x = n.simulate([(0.0, "fan_exhaust")], t_end=0.4, **kw)
    r.kv(f"  {nm}: 0.1, 0.2, 0.3 s", ", ".join(f"{x[np.searchsorted(x[:, 0], t - 1e-9), 1]:.2f}" for t in (.1, .2, .3)))
r.kv("  model: f at 0.1, 0.2, 0.3 s", ", ".join(f"{one[np.searchsorted(one[:, 0], t), 1]:.2f}" for t in (.1, .2, .3)))
r.kv("  energy missing at the lowest point", E * (1 - (one[k, 1] / 50) ** 2), ".1f", "kJ")
write_csv("diagrams/data/ch52-one.csv", ["t", "f", "pm", "load"], [[x[0], x[1], x[2], x[4]] for x in one[: int(8 / .002):10]])
r.line()
r.line("one change at a time, all at once")
for nm, kw in [("base", {}), ("first step 0.3", {"first": .3}), ("first step 0.6", {"first": .6}), ("first step 0.8", {"first": .8}), ("first step 1.0", {"first": 1.0}),
               ("turbo lag 1 s", {"tau_t": 1.0}), ("inertia x 2", {"H": 2.0}), ("no starting excess", {"no_excess": True}),
               ("no starting excess and first step 1.0", {"no_excess": True, "first": 1.0}),
               ("400 kVA", {"S_gen": 400.0}), ("500 kVA", {"S_gen": 500.0}), ("630 kVA", {"S_gen": 630.0})]:
    o = n.simulate(n.at_once(), t_end=60, **kw)
    end = "stalls at %.2f s" % o[-1, 0] if o[-1, 1] < 26 else "lowest %.1f Hz, ends %.2f" % (o[:, 1].min(), o[-1, 1])
    r.kv("  " + nm, end)
two = [(0.0, g) for g in n.MOTORS]
o = n.simulate(two, t_end=60); r.kv("  three motors only", f"lowest {o[:, 1].min():.1f} Hz, ends {o[-1, 1]:.2f}")
o = n.simulate([x for x in n.at_once() if x[1] not in n.MOTORS], t_end=60)
r.kv("  no motors", f"lowest {o[:, 1].min():.1f} Hz, ends {o[-1, 1]:.2f}")
r.line()
r.line("in steps, one change at a time")
for nm, gap, kw in [("5 s, first step 0.5", None, {}), ("5 s, 0.4", None, {"first": .4}), ("5 s, 0.3", None, {"first": .3}), ("5 s, 0.25", None, {"first": .25}),
                    ("5 s, half the inertia", None, {"H": .5}), ("5 s, integral gain 10 instead of 1.5", None, {"Ki": 10.}),
                    ("5 s, 0.3, turbo lag 8 s", None, {"first": .3, "tau_t": 8.}), ("2 s, 0.5", 2., {}), ("2 s, 0.3", 2., {"first": .3}),
                    ("1 s, 0.5", 1., {}), ("1 s, 0.3", 1., {"first": .3})]:
    o = n.simulate(n.in_steps(gap), t_end=90, **kw)
    t0 = n.in_steps()[0][0]
    r.kv("  " + nm, f"stalls {o[-1, 0] - t0:.1f} s after the first step" if o[-1, 1] < 26 else f"lowest {o[:, 1].min():.2f} Hz, settled {n.settled(o):.0f} s")
r.line("all 720 orders of the six groups (time step 5 ms)")
for gap, first in ((5., .5), (5., .3), (1., .5), (1., .3)):
    od, low = n.all_orders(gap, first)
    ok = low > 0
    base = low[od.index(tuple(g for _, g in n.in_steps()))]
    r.kv(f"  {gap:.0f} s, first step {first}", f"{(~ok).sum()} stall" + (f"; others lowest {low[ok].min():.2f} to {low[ok].max():.2f} Hz" if ok.any() else ""))
    r.kv("    the order of the lesson", base, ".2f", "Hz (0: stalls)")
r.save(c.out("l_night"))
