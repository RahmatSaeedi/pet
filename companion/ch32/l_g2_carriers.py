"""Lesson g2: which nuclides carry the photon power of one discharged element
at 1 d, 30 d, 1 a and 10 a (same Chapter 22 network and history as lesson g).
Slow (about 80 s)."""
import numpy as np
import common as c
import model as m
from homayoun import data
from homayoun.chapters import load

c22 = load(22, "common")
m22 = load(22, "model")
r = c.Report()
net = c22.network()
mix = c22.mix_hrr()
share = int(data.reg("hrr.plates_standard")) / int(data.reg("hrr_safety13.plates_total"))
ncyc = int(c22.ch22("storage")["cycles_in_core"])
N0 = m22.history_inventory(net, mix, c22.cycle_segments(ncyc, frac=share))
Fcore = float(data.reg("hrr.power")) * 1e6 * float(data.reg("hrr.fissions_per_joule"))
names = net.names
nuc = c.nuc()
# [start: carriers]
me = data.nuclear()["mass_excess"]

def s_n(a, b):                      # neutron separation energy, MeV
    return (me[a]["value"] + me["n"]["value"] - me[b]["value"]) / 1e3


thr = {"Be-9": s_n("Be-8", "Be-9"), "D": s_n("H-1", "H-2")}
cool = (("1 d", 86400.0), ("30 d", 2.592e6),
        ("1 a", 3.1536e7), ("10 a", 3.1536e8))
for lab, t in cool:
    Nt = m22._ode(net, N0, (0.0, t), [t])[:, -1] * Fcore
    A = net.lam * Nt                                  # Bq of every nuclide
    p = A * net.e_em * m.MEV_J                  # photon W, each
    top = np.argsort(p)[::-1][:5]
    r.line(f"cooling {lab}: total photon power {p.sum():.2f} W")
    rows = [[names[i], p[i] / p.sum(), p[i], np.log(2) / net.lam[i] / 86400.0]
            for i in top]
    r.table(["nuclide", "share", "W", "T1/2 d"], rows,
            ["", ".3f", ".3f", ".4g"])
    r.line(f"  five largest carry {p[top].sum() / p.sum():.3f} of the power")
    # whole covered inventory: photon power in lines above the
    # Be-9 and D thresholds
    cov = sum(p[i] for i, n in enumerate(names) if n in nuc)
    above = {k: 0.0 for k in thr}
    for i, n in enumerate(names):
        if n not in nuc:
            continue
        ln = c.lines(n)
        etot = sum(E * y for E, y in ln)
        if etot <= 0.0:
            continue
        for k, s in thr.items():
            hi = sum(E * y for E, y in ln if E > s * 1e3)
            above[k] += p[i] * hi / etot
    r.line(f"  line-data coverage of the power {cov / p.sum():.4f}")
    for k, lab in (("Be-9", "Be-9"), ("D", "D")):
        r.line(f"  above {lab} threshold: of covered {above[k] / cov:.4f}, "
               f"of net power {above[k] / p.sum():.4f}")
    r.line()
# [end: carriers]
r.save(c.out("l_g2_carriers"))
