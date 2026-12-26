"""Plot data for the Chapter 32 figures.
ch32-n16.csv: N-16 activity in the water that left the core, against the
delay time (closed form, activity of the water passing in 1 s).
ch32-spent.csv: photon power and unshielded air kerma at 1 m of one spent
element against cooling time, read from the printed table of l_g_spent."""
import math
import os
import re

import numpy as np

import common as c

ROOT = c.ROOT
lam = c.lam("N-16")
A1 = float(c.printed("companion/ch32/expected/l_d_n16.txt",
                     "activity in the water passing in 1 s"))
t = np.concatenate([np.arange(0, 120.1, 2.0)])
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-n16.csv"),
           np.column_stack([t, A1 * np.exp(-lam * t) / 1e9]),
           delimiter=",", header="t,A_GBq", comments="", fmt="%.6g")

rows = []
days = {"d": 1.0, "a": 365.25}
pat = re.compile(r"^(\d+) (d|a)\s+([\d.]+)\s+([\d.]+)\s+([\d.e+]+)\s+([\d.]+)\s+([\d.e+]+)\s*$")
for line in open(os.path.join(ROOT, "companion/ch32/expected/l_g_spent.txt"), encoding="utf-8"):
    m = pat.match(line.rstrip())
    if m:
        rows.append((float(m.group(1)) * days[m.group(2)], float(m.group(4)), float(m.group(7))))
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-spent.csv"), np.array(rows),
           delimiter=",", header="days,photon_W,Gy_h", comments="", fmt="%.6g")
# the bolt: four nuclides against time (days, log axis from 0.1 d)
import l_e_struct as st  # noqa: E402
tb = np.geomspace(0.05, 11000.0, 141)
kb = [st.bolt_kerma(x * 86400.0) for x in tb]
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-bolt.csv"),
           np.column_stack([tb] + [[max(k[n], 1e-3) for k in kb] for n in ("Mn-56", "Fe-59", "Mn-54", "Co-60")]
                           + [[sum(k.values()) for k in kb]]),
           delimiter=",", header="d,mn,fe,mnf,co,sum", comments="", fmt="%.6g")
# mu_en/rho of air
Ea, ma = c.air()
import model as mm  # noqa: E402
ee = np.geomspace(0.03, 10.0, 80)
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-muen.csv"),
           np.column_stack([ee, [mm.mu_en_air(x, Ea, ma) for x in ee]]),
           delimiter=",", header="E,mu", comments="", fmt="%.6g")
# molybdenum capsule with technetium, mGy/h
import l_chart as lc  # noqa: E402
f = lc.SRC["mo"][1]
th = np.arange(0.0, 168.1, 2.0)
A_mo = c.ho(25, "mo_ng.Mo-99.phi_th_trap.eob.A_GBq") * 1e3
fw = lc.moly(A_mo, washed=True)
lm = c.lam("Mo-99")
mo0 = fw(0.0)                                   # the washed column starts with molybdenum alone
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-moly.csv"),
           np.column_stack([th, [f(x * 3600) / 1e3 for x in th], mo0 * np.exp(-lm * th * 3600) / 1e3,
                            [(f(x * 3600) - mo0 * math.exp(-lm * x * 3600)) / 1e3 for x in th],
                            [fw(x * 3600) / 1e3 for x in th]]),
           delimiter=",", header="h,sum,mo,tc,washed", comments="", fmt="%.6g")
# Ba-140 / La-140 after pure Ba-140
lb, ll = c.lam("Ba-140"), c.lam("La-140")
td = np.arange(0.0, 40.1, 0.5)
la = ll / (ll - lb) * (np.exp(-lb * td * 86400) - np.exp(-ll * td * 86400))
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-chain.csv"),
           np.column_stack([td, np.exp(-lb * td * 86400), la, np.exp(-ll * td * 86400)]),
           delimiter=",", header="d,ba,la,lafree", comments="", fmt="%.6g")
# O-16(n,p) and the fission spectrum near the threshold
Es, sg = c.o16np()
E, chi = c.pfns()
g = np.arange(0.0, 16.01, 0.1)
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-tail.csv"),
           np.column_stack([g, np.interp(g, E, chi), np.interp(g, Es, sg, left=0.0) * 1e3]),
           delimiter=",", header="E,chi,mb", comments="", fmt="%.6g")
# the first minute after a delay tank and the hall: Ar-41 against time
hall = "companion/ch32/expected/l_f3_hall.txt"
P = c.printed(hall, "production (lesson d4)")
la41 = c.lam("Ar-41") * 3600
tt = np.arange(0.0, 12.01, 0.1)
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-hall.csv"),
           np.column_stack([tt] + [[P * la41 / (la41 + nu) * (1 - math.exp(-(la41 + nu) * x)) / 2000 / 1e3 for x in tt]
                                   for nu in (0.0, 0.5, 1.0, 4.0)]),
           delimiter=",", header="h,n0,n05,n1,n4", comments="", fmt="%.6g")
# F-18 batch: bombardment 2 h, then decay, activity / saturation
lf = c.lam("F-18") * 3600
tm = np.arange(0.0, 9.01, 0.05)
np.savetxt(os.path.join(ROOT, "diagrams", "data", "ch32-timeline.csv"),
           np.column_stack([tm, [(1 - math.exp(-lf * x)) if x <= 1 else (1 - math.exp(-lf)) * math.exp(-lf * (x - 1)) for x in tm]]),
           delimiter=",", header="h,a", comments="", fmt="%.6g")
print("fig_data: n16 points", len(t), "spent rows", len(rows))
