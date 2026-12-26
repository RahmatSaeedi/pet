"""Lesson c3: build-up to saturation and decay after shutdown.  Closed form
(single nuclide: saturation 1 - exp(-lam t) times the yield-fed rate) against
the network inventory, then the decay table at 1 h, 1 d, 7 d, 30 d."""
import math

import numpy as np

import common as c
import chain as ch
from common import Report, m

m22 = c.load(22, "model")
net = ch.network()
r = Report()
seg_cyc = c.c22().cycle()
F = c.c22().fission_rate()
r.line("Saturation: activity after one full cycle against the network")
rows = []
Tc = seg_cyc["fpd"] * 86400.0
Nc = m22.history_inventory(net, c.c22().mix_hrr(), [(Tc, F)])
for nm in ("Xe-133", "I-131", "Cs-137", "Sr-90"):
    i = net.index(nm)
    a_net = net.lam[i] * Nc[i]
    # cumulative-chain closed form is not available (precursors); use the
    # saturated network activity as the denominator
    Ns = m22.steady_inventory(net, c.c22().mix_hrr(), F)
    a_sat = net.lam[i] * Ns[i]
    one = 1.0 - math.exp(-net.lam[i] * Tc)
    rows.append([nm, a_net / a_sat, one])
r.table(["nuclide", "network A/A_sat", "1-exp(-lam T)"], rows,
        ["s", ".4f", ".4f"])
r.line("cycle length (Chapter 14) .... %.2f d" % seg_cyc["fpd"])
r.line()
times = [0.0, 3600.0, 86400.0, 7 * 86400.0, 30 * 86400.0]
t = np.array(times[1:])
Nt = m22._ode(net, ch.n_shutdown(), (0.0, float(t[-1])), t)
r.line("Decay after shutdown: A(t)/A(0)")
rows = []
A0 = net.lam * ch.n_shutdown()
for nm in ("Kr-88", "Xe-135", "I-135", "I-133", "Xe-133", "I-131", "Cs-137"):
    i = net.index(nm)
    rows.append([nm] + [float(net.lam[i] * Nt[i, j] / A0[i]) for j in range(4)])
r.table(["nuclide", "1 h", "1 d", "7 d", "30 d"], rows,
        ["s", ".4g", ".4g", ".4g", ".4g"])
tot = [float((net.lam[:, None] * Nt)[:, j].sum() / A0.sum()) for j in range(4)]
r.line("all nuclides: " + "  ".join(f"{v:.4g}" for v in tot))
c.save(r, "l_c3_decay")
