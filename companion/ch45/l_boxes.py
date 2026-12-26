"""The answer table of the puzzle: boxes of five frequencies on the ground and on the roof,
for the record of the chapter and as an average over the 400 records; what each cause does alone;
the three modes of the roof; the start of a regular shaking."""
import json
import math
import os

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import Report

pi = math.pi
FS = (3.2, 4.0, 6.0, 10.0, 30.0)
t, a, dt = s.ground()
fl = s.floors(a, dt)
n = s.P["n_records"]
r = Report()


def row(acc):
    roof = s.floors(acc, dt)[2]
    pg, pr = s.pga(acc), s.pga(roof)
    out = [pg, pr]
    for f in FS:
        out += [s.peak(acc, dt, f), s.peak(roof, dt, f)]
    # the roof motion replaced by the ground motion brought to the roof peak: height without rhythm
    out += [s.peak(acc, dt) * pr / pg, s.peak(roof, dt, s.F, s.P["zeta_high"]), s.peak(roof, dt, s.F, .05), s.peak(acc, dt, s.F, .05)]
    return out


one = np.array(row(a))
R = np.array([row(s.ground(s.P["seed0"] + i)[1]) for i in range(1, n + 1)])
lin = lambda x, h=None: np.array([s.bolts(y, h)[2] for y in np.atleast_1d(x)])
ell = lambda x, h=None: np.array([s.bolts(y, h)[3] for y in np.atleast_1d(x)])
ten = lambda x: np.array([s.bolts(y)[0] > 0 for y in np.atleast_1d(x)])

r.line("building: roof peak / ground peak")
b = R[:, 1] / R[:, 0]
r.kv("record of the chapter", one[1] / one[0], ".3f")
r.kv("mean of the records", b.mean(), ".3f")
r.kv("smallest, largest", b.min(), ".3f")
r.kv("largest", b.max(), ".3f")
r.kv("share of records below the chapter's", (b < one[1] / one[0]).mean(), ".3f")
r.line()
r.line("              record of the chapter             mean of the records")
B = []
r.line("place f Hz  times   a g    I1    I2 | times   a g    I1   T>0   I1>1   I2>1")
for j, (nm, base) in enumerate((("ground", 0), ("roof", 1))):
    for k, f in enumerate(FS):
        i = 2 + 2 * k + j
        x, X = one[i], R[:, i]
        B.append(dict(place=nm, f=f, k=x / one[base], a=x, lin=lin(x)[0], K=(X / R[:, base]).mean(), A=X.mean(), LIN=lin(X).mean(),
                      share=(lin(X) > 1).mean(), T=np.mean([s.bolts(y)[0] for y in X]), V=np.mean([s.bolts(y)[1] for y in X])))
        r.line(f"{nm:<6}{f:4.1f} {x / one[base]:5.2f} {x:6.3f} {lin(x)[0]:5.3f} {ell(x)[0]:5.3f} |"
               f"{(X / R[:, base]).mean():5.2f} {X.mean():6.3f} {lin(X).mean():5.3f} {ten(X).mean():5.3f} {(lin(X) > 1).mean():6.4f} {(ell(X) > 1).mean():6.4f}")
r.line()
json.dump([{k: v if isinstance(v, str) else float(v) for k, v in b_.items()} for b_ in B],
          open(os.path.join(c.HERE, "expected", "boxes.json"), "w", encoding="utf-8", newline="\n"), indent=1)
r.line("4 Hz box, mean of the records: tension and shear of one anchor (kN)")
for b_ in B:
    if b_["f"] == 4.0:
        r.line(f"  {b_['place']:<7} T {b_['T']:6.2f}   V {b_['V']:6.2f}")
r.kv("roof peak, mean of the records", R[:, 1].mean(), ".3f", "g")
g4, r4 = R[:, 4] / R[:, 0], R[:, 5] / R[:, 1]
r.line("4 Hz box: its own factor on the roof over its own factor on the ground")
r.kv("record of the chapter", (one[5] / one[1]) / (one[4] / one[0]), ".3f")
r.kv("mean of the records", (r4 / g4).mean(), ".3f")
r.kv("share of records below one", (r4 < g4).mean(), ".3f")
r.kv("share of records at or above the chapter's", ((r4 / g4) >= (one[5] / one[1]) / (one[4] / one[0])).mean(), ".3f")
r.kv("largest linear sum, one cause alone", max(lin(R[:, 4]).max(), lin(R[:, 1]).max(), lin(R[:, 11]).max()), ".3f")
r.kv("damping 0.05: factor on the ground", (R[:, 15] / R[:, 0]).mean(), ".2f")
r.kv("damping 0.05: factor on the roof", (R[:, 14] / R[:, 1]).mean(), ".2f")
r.line()
r.line("ground motion multiplied to the roof peak (no rhythm of the roof), 4 Hz box")
r.kv("record of the chapter, a", one[12], ".3f", "g")
r.kv("linear sum", lin(one[12])[0], ".3f")
r.kv("squares", ell(one[12])[0], ".3f")
r.kv("records with linear sum above one", (lin(R[:, 12]) > 1).mean(), ".3f")
r.kv("records with squares above one", (ell(R[:, 12]) > 1).mean(), ".3f")
r.line()
r.line("one change on the roof box: share with linear sum > 1, squares > 1")
r.line(f"  damping 0.10       {(lin(R[:, 13]) > 1).mean():.3f}  {(ell(R[:, 13]) > 1).mean():.3f}")
r.line(f"  mass at 0.5 m      {(lin(R[:, 5], s.P['h_low_m']) > 1).mean():.3f}  {(ell(R[:, 5], s.P['h_low_m']) > 1).mean():.3f}")
r.line()

# --- the roof of the chapter's record, mode by mode
M, K = c.bldg3()
w, ph = m.modes(M, K)
gam, _ = m.participation(M, ph)
X = [gam[i] * ph[2, i] * m.abs_acc(a, dt, w[i], s.ZS) / s.G for i in range(3)]
tot = sum(X)
j = int(np.argmax(np.abs(tot)))
pk = [float(np.abs(x).max()) for x in X]
r.line("roof by modes: share, peak (g), its time (s), value when the sum peaks (g)")
sg = math.copysign(1, tot[j])
for i in range(3):
    r.line(f"  mode {i + 1}: {gam[i] * ph[2, i]:7.3f} {pk[i]:8.5f} {t[int(np.argmax(np.abs(X[i])))]:7.3f} {sg * X[i][j]:8.4f}")
r.kv("true peak", abs(tot[j]), ".4f", "g")
r.kv("time of the true peak", t[j], ".3f", "s")
r.kv("sum of the three peaks", sum(pk), ".4f", "g")
r.kv("  too high by", (sum(pk) / abs(tot[j]) - 1) * 100, ".1f", "percent")
sq = math.sqrt(sum(p * p for p in pk))
r.kv("root of the sum of squares", sq, ".4f", "g")
r.kv("  too high by", (sq / abs(tot[j]) - 1) * 100, ".1f", "percent")
r.kv("4 Hz box fed by mode 1 alone", s.peak(X[0] * s.G, dt), ".3f", "g")
r.line()

# --- a regular floor at the first mode, started from rest, under the 4 Hz box
f1 = w[0] / 2 / pi
tt = np.arange(0, 30, .001)
r.line("regular floor at mode 1, 4 Hz box from rest: peak ratio in 3 s, and after 25 s")
q = []
for d in np.arange(0, 180, 15):
    y = np.abs(m.abs_acc(np.sin(2 * pi * f1 * tt + d * pi / 180), .001, 2 * pi * s.F, s.Z))
    q.append((y[:3000].max(), y[25000:].max()))
q = np.array(q)
r.line(f"  smallest and largest start {q[:, 0].min():.2f} {q[:, 0].max():.2f}   steady {q[:, 1].mean():.2f}   formula {m.transmissibility(f1 / s.F, s.Z):.2f}")
c.publish(roof_sum=sum(pk), roof_srss=sq, roof_th=abs(tot[j]))
r.save(c.out("l_boxes"))
