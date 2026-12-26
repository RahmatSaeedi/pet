"""Validation of the summation: U-235 after infinite operation against the
measured Dickens et al. (1977) data and the ANS-5.1-1979 23-group fit
(LA-7452-MS Table XI). F(t, inf) in MeV per fission."""
import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

net = c.network()
ref = data.nuclear()["decay_heat_reference"]
dk = ref["dickens1977_u235"]
a79 = np.array(ref["ans79_u235"]["alpha"])
l79 = np.array(ref["ans79_u235"]["lam"])
t = np.array(dk["t_s"], float)
Ninf = m.history_inventory(net, c.mix_u235(), [(m.T_INF, 1.0)])   # ANS "infinite"
H = m.cooling_heat(net, Ninf, t)          # MeV/s per (fission/s) = MeV per fission
F79 = np.exp(-np.outer(t, l79)) @ (a79 / l79 * (1 - np.exp(-l79 * m.T_INF)))
r = Report()
r.line("U-235, operation for 1e13 s ('infinite'): F(t) in MeV per fission")
r.kv("ANS-79 sum alpha/lambda (all time)", float(np.sum(a79 / l79)), ".3f", "MeV")
r.kv("summation, all time", m.total_decay_energy(net, c.mix_u235())[2], ".3f", "MeV")
rows = []
for i, ti in enumerate(t):
    rows.append([f"{ti:g}", dk["total"][i], dk["sigma"][i], H[i, 2], F79[i],
                 H[i, 2] / dk["total"][i], F79[i] / dk["total"][i]])
r.table(["t s", "Dickens", "1 sd", "sum", "ANS79", "sum/D", "ANS/D"], rows,
        ["", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f"])
z = (H[:, 2] - np.array(dk["total"])) / np.array(dk["sigma"])
r.kv("mean of sum/Dickens", float(np.mean(H[:, 2] / np.array(dk["total"]))), ".3f")
r.kv("largest |sum - Dickens| / sigma", float(np.max(abs(z))), ".2f")
r.line("beta and gamma parts at 100 s and 1e4 s (summation / Dickens):")
for x in (100.0, 10000.0):
    i = int(np.argmin(abs(t - x)))
    r.kv(f"  t = {x:g} s beta", f"{H[i,0]:.3f} / {dk['beta'][i]:.3f}")
    r.kv(f"  t = {x:g} s gamma", f"{H[i,1]:.3f} / {dk['gamma'][i]:.3f}")
ww = 0.0622 * (t ** -0.2) * c.q_fission_MeV()
i = int(np.argmin(abs(t - 100)))
r.kv("Way-Wigner 0.0622 t^-0.2 x Q at 100 s", float(ww[i]), ".3f", "MeV")
r.kv("  ratio to Dickens, to the summation",
     f"{ww[i] / dk['total'][i]:.3f}, {ww[i] / H[i, 2]:.3f}")
r.save(c.out("l_validate"))
write_csv(c.csv("validate"), ["t", "dickens", "sigma", "summation", "ans79"],
          [[ti, dk["total"][i], dk["sigma"][i], H[i, 2], F79[i]] for i, ti in enumerate(t)])
