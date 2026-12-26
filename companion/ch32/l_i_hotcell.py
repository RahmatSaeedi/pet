"""Lesson i / WE 32-4: time-dependent hot-cell inventory over one teaching
week. Activities from Chapter 1 (FDG EOB batch), Chapter 26 (Ch 5-basis demand
per cycle) and the cycle length of Chapter 31's production basis."""
import math
import numpy as np
import common as c
import model as m
from homayoun import data

r = c.Report()
hc = c.reg("hotcell_week")
cycle_d = float(data.reg("ch31.allocation")["cycle_fpd"])
wk = 7.0 / cycle_d
A_lu = c.ho(26, "demand.Lu_Ch_5_basis.GBq_per_cycle") * wk
A_i = c.ho(26, "demand.I-131_Ch_5_basis.GBq_per_cycle") * wk
A_cu = c.ho(26, "demand.Cu-64_Ch_5_basis.GBq_per_cycle") * wk
A_eob = float(hc["fdg_batch_GBq_EOB"])
A_f = A_eob * math.exp(-c.lam("F-18") * float(hc["fdg_eob_to_cell_min"]) * 60.0)   # on arrival at the cell
r.kv("cycle length (Ch 31 basis)", cycle_d, ".2f", "d")
r.kv("weeks per cycle", 1 / wk, ".3f")
r.table(["product", "GBq per week/batch"],
        [["F-18 (daily batch, EOB)", A_eob], ["F-18 (daily batch, on arrival)", A_f], ["Lu-177 (Ch 5 basis)", A_lu],
         ["I-131 (Ch 5 basis)", A_i], ["Cu-64 (Ch 5 basis)", A_cu]], ["", ".3f"])
# entries: (t_in h, t_out h, A Bq, nuclide); day 0 = Monday 00:00
ent = []
for d in range(5):
    ent.append((24 * d + 6 + float(hc["fdg_eob_to_cell_min"]) / 60, 24 * d + 6 + float(hc["fdg_eob_to_cell_min"]) / 60 + float(hc["fdg_cell_hours"]), A_f * 1e9, "F-18"))
d_lu, d_i, d_cu = int(hc["lu_batch_day"]), int(hc["i131_batch_day"]), int(hc["cu_batch_day"])
ent.append((24 * d_lu + 9, 24 * d_lu + 17, A_lu * 1e9, "Lu-177"))
ent.append((24 * d_i + 9, 24 * d_i + 17, A_i * 1e9, "I-131"))
ent.append((24 * d_cu + 8, 24 * d_cu + 14, A_cu * 1e9, "Cu-64"))
lam_of = lambda n: c.lam(n)
th = np.union1d(np.arange(0.0, 168.0, 0.25), [e[0] for e in ent] + [e[1] - 1e-6 for e in ent])   # entries are the peaks
A = m.inventory(th * 3600.0, [(a * 3600, b * 3600, x, n) for a, b, x, n in ent], lam_of)
names = [e[3] for e in ent]
G = np.array([c.gamma_K(n) for n in names])
Ephot = np.array([m.energy_per_decay_keV(c.lines(n)) for n in names])
Kt = (A * G).sum(axis=1) / 1e6 / 1e6          # Gy/h at 1 m, all in one cell
Wt = (A * Ephot * 1e3 * 1.602176634e-19).sum(axis=1)   # W photon power
Tot = A.sum(axis=1)
i = int(np.argmax(Kt))
# Each peak falls at its own hour, so each prints its own hour, under a
# label of its own (D-976(b)). Two chapters divided the kerma peak by the
# activity peak off these adjacent lines and called the quotient a
# shielding Gamma; it is a property of no instant. Distinct labels because
# common.printed() returns the FIRST regex match for a label.
ja = int(np.argmax(Tot))
jw = int(np.argmax(Wt))
r.line()
r.kv("peak kerma yardstick (one shared cell)", Kt[i], ".3e", "Gy/h")
r.kv("  at hour of the week", th[i], ".2f")
r.kv("  total activity then", Tot[i] / 1e9, ".2f", "GBq")
r.kv("peak total activity", Tot[ja] / 1e9, ".2f", "GBq")
r.kv("  activity peak at hour", th[ja], ".2f")
r.kv("peak photon power in the cell", Wt[jw], ".3e", "W")
r.kv("  photon-power peak at hour", th[jw], ".2f")
r.line("the three peaks above fall at DIFFERENT hours: a ratio of two of")
r.line("them is a quantity at no hour. For a kerma-per-activity figure use")
r.line("the kerma peak with the activity printed beside it at that hour.")
r.line()
# which product sets the peak, and the dedicated-cell alternative
prod = {}
for j, n in enumerate(names):
    prod.setdefault(n, np.zeros(len(th)))
    prod[n] += A[:, j] * G[j] / 1e12
rows = [[n, v.max(), th[int(np.argmax(v))]] for n, v in prod.items()]
r.line("peak per product (dedicated cell), Gy/h at 1 m")
r.table(["product", "peak Gy/h", "at hour"], rows, ["", ".3e", ".2f"])
r.kv("shared-cell peak / largest dedicated peak", Kt.max() / max(v.max() for v in prod.values()), ".3f")
r.line()
idx = lambda h: int(np.argmin(abs(th - h)))
rows = [[h, A[idx(h)].sum() / 1e9, Kt[idx(h)]] for h in (6.0, 8.0, 10.0, 12.0, 30.0, 33.0, 57.0, 81.0, 105.0, 129.0)]
r.table(["hour", "total GBq", "Gy/h at 1 m"], rows, [".0f", ".2f", ".3e"])
r.line()
G_f = c.gamma_K("F-18")
r.kv("F-18 batch on arrival, alone", A_f * G_f / 1e3, ".3e", "Gy/h")
r.kv("  the same with the EOB activity", A_eob * G_f / 1e3, ".3e", "Gy/h")
Ke = Kt + (A[:, [n == "F-18" for n in names]].sum(axis=1) * (A_eob / A_f - 1) * G_f) / 1e12
r.kv("peak of the week with the EOB activity", Ke.max(), ".3e", "Gy/h")
r.kv("  hour of the week", th[int(np.argmax(Ke))], ".2f")
r.kv("total activity peak with the EOB activity", float((Tot + A[:, [n == "F-18" for n in names]].sum(axis=1) * (A_eob / A_f - 1)).max()) / 1e9, ".2f", "GBq")
# time-integrated: kerma-hours per product in the week (activity x time)
r.line()
# [start: integral]
integ = {}
for (ti, to, a0, n), g in zip(ent, G):
    lam = c.lam(n) * 3600.0                           # 1/h
    integ[n] = integ.get(n, 0.0) + (a0 * g / 1e12
                                    * (1 - math.exp(-lam * (to - ti))) / lam)
# [end: integral]
trap = {n: float(m._trapz(v, th)) for n, v in prod.items()}
r.table(["product", "Gy h exact", "trapezoid"], [[n, integ[n], trap[n]] for n in integ], ["", ".3e", ".3e"])
np.savetxt(c.ROOT + "/diagrams/data/ch32-hotcell.csv", np.column_stack([th, Tot / 1e9, Kt]),
           delimiter=",", header="hour,total_GBq,Gy_per_h_1m", comments="", fmt="%.6g")
r.save(c.out("l_i_hotcell"))
