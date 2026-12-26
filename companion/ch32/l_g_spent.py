"""Lesson g: photon source of a discharged HRR element, from Chapter 22's
ENDF/B-VIII.0 summation network (read through Chapter 22's own functions).
Slow (about 80 s): the 923-nuclide history is integrated once."""
import math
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
seg = c22.cycle_segments(ncyc, frac=share)
N0 = m22.history_inventory(net, mix, seg)
Fcore = float(data.reg("hrr.power")) * 1e6 * float(data.reg("hrr.fissions_per_joule"))
r.kv("cycles in the core (Ch 22 register)", ncyc)
r.kv("one element's power share", share, ".4f")
r.kv("core fission rate", Fcore, ".3e", "1/s")
times = [("1 d", 86400.0), ("7 d", 604800.0), ("30 d", 2.592e6), ("100 d", 8.64e6),
         ("1 a", 3.1536e7), ("10 a", 3.1536e8)]
nuc = c.nuc()
names = net.names
inset = np.array([n in nuc for n in names])
Gk = np.array([c.gamma_K(n) if n in nuc else 0.0 for n in names])
phot = np.array([m.photons_per_Bq(nuc[n]["lines"]) if n in nuc else 0.0 for n in names])
rows = []
spec = {}
bands = [(0.03, 0.3), (0.3, 0.6), (0.6, 1.0), (1.0, 1.5), (1.5, 2.5), (2.5, 9.0)]
for lab, t in times:
    Nt = m22._ode(net, N0, (0.0, t), [t])[:, -1] * Fcore
    A = net.lam * Nt                                       # Bq of every nuclide
    pg = float(A @ net.e_em) * m.MEV_J                     # W photon (ENDF mean photon energy)
    pb = float(A @ net.e_lp) * m.MEV_J
    cov = float((A[inset] * net.e_em[inset]).sum() / (A * net.e_em).sum())
    nph = float((A * phot).sum())
    K = float((A * Gk).sum()) / 1e6 / 1e6                  # Gy/h at 1 m
    rows.append([lab, pb, pg, nph, cov, K])
    sp = []
    for lo, hi in bands:
        s = 0.0
        for i in np.where(inset)[0]:
            for E_keV, y in nuc[names[i]]["lines"]:
                if lo <= E_keV / 1e3 < hi:
                    s += A[i] * y
        sp.append(s)
    spec[lab] = sp
r.line()
r.table(["cooling", "beta W", "photon W", "photons/s", "coverage", "Gy/h @1 m"],
        rows, ["", ".1f", ".2f", ".3e", ".3f", ".3e"])
r.line("photon W = network photon power (ENDF mean gamma + X + 511);")
r.line("coverage = share of it carried by nuclides with line data here;")
r.line("Gy/h = unshielded point-source air kerma of the covered nuclides")
r.line()
r.line("photon rate by energy band, photons/s per element")
hdr = ["band MeV"] + [lab for lab, _ in times]
rowsb = []
for k, (lo, hi) in enumerate(bands):
    rowsb.append([f"{lo:g}-{hi:g}"] + [spec[lab][k] for lab, _ in times])
r.table(hdr, rowsb, [""] + [".2e"] * len(times))
r.line()
# the element at 1 a: who carries the photons
t = 3.1536e7
Nt = m22._ode(net, N0, (0.0, t), [t])[:, -1] * Fcore
A = net.lam * Nt
share_i = A * net.e_em / (A * net.e_em).sum()
top = np.argsort(share_i)[::-1][:6]
r.line("largest photon-power carriers at 1 a")
r.table(["nuclide", "share", "A Bq"], [[names[i], share_i[i], A[i]] for i in top], ["", ".3f", ".3e"])
# comparison with Chapter 22's printed total element power
r.line()
tot = []
for lab, t in times[:1] + times[4:5] + times[5:]:
    Nt = m22._ode(net, N0, (0.0, t), [t])[:, -1] * Fcore
    tot.append((lab, float((net.lam * Nt) @ net.e_tot) * m.MEV_J))
r.line("total decay power per element (Ch 22 prints 1771.3 / 56.0 / 4.8 W)")
r.table(["cooling", "total W"], [[a, b] for a, b in tot], ["", ".1f"])
# more times for the time chart (diagrams/data/ch32-chart-spent.csv)
tt = [86400.0 * x for x in (1, 2, 4, 7, 14, 30, 60, 100, 200)] + [3.15576e7 * x for x in (1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30)]
NN = m22._ode(net, N0, (0.0, tt[-1]), tt) * Fcore
Kt = [float((net.lam * NN[:, i] * Gk).sum()) / 1e6 for i in range(len(tt))]        # uGy/h
np.savetxt(c.ROOT + "/diagrams/data/ch32-chart-spent.csv", np.column_stack([tt, Kt]),
           delimiter=",", header="s,uGy_h", comments="", fmt="%.6g")
r.line()
r.kv("air kerma rate at 1 m after 30 a", Kt[-1] / 1e6, ".3f", "Gy/h")
r.save(c.out("l_g_spent"))
