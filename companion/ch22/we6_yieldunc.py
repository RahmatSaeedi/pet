"""Extra WE (M): how uncertain is the summation decay power because of the
fission yields? Adjoint importances of every independent yield, then a
Monte Carlo over the ENDF/B-VIII.0 1-sigma yield uncertainties (treated as
independent and normal, truncated at zero; ENDF/B-VIII.0 gives no yield
covariances). One Ch 14 cycle, U-235 yields (93 % of the HRR fissions)."""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

net = c.network()
mc = c.ch22("yield_mc")
T1 = c.cycle()["fpd"] * 86400.0
F = c.fission_rate()
y = net.y["U-235"]
dy = net.dy["U-235"]
rng = np.random.default_rng(int(mc["seed"]))
ns = int(mc["samples"])
r = Report()
r.line("Yield uncertainty of the decay power after one cycle (U-235 yields)")
r.kv("samples, seed", f"{ns}, {int(mc['seed'])}")
rows, tops = [], {}
for lab, t in [("10 s", 10.0), ("1 h", 3600.0), ("1 d", 86400.0)]:
    v = m.adjoint_weights(net, t, T1)
    P = F * float(v @ y) * c.MEV / c.P_NOM
    Nd = m.history_inventory(net, {"U-235": 1.0}, [(T1, F)])
    Pd = m.cooling_heat(net, Nd, np.array([t]))[0, 2] * c.MEV / c.P_NOM
    lin = np.sqrt(np.sum((v * dy) ** 2)) / float(v @ y)
    s = np.clip(y + dy * rng.standard_normal((ns, len(y))), 0.0, None)
    Ps = F * (s @ v) * c.MEV / c.P_NOM
    rows.append([lab, P, Pd, lin, Ps.std() / Ps.mean(), Ps.mean() / P - 1])
    contrib = (v * dy) ** 2
    k = np.argsort(contrib)[::-1][:4]
    tops[lab] = [(net.names[i], float(contrib[i] / contrib.sum())) for i in k]
r.table(["t", "P/P0 adj", "P/P0 dir", "rel sd lin", "rel sd MC", "MC bias"], rows,
        ["", ".5f", ".5f", ".4f", ".4f", ".4f"])
r.line("(adj: F v.y from the adjoint; dir: forward network; lin: first-order)")
r.line("largest shares of the variance (yield of nuclide):")
for lab, tp in tops.items():
    r.line(f"  {lab}: " + ", ".join(f"{n} {sh:.3f}" for n, sh in tp))
r.save(c.out("we6_yieldunc"))
