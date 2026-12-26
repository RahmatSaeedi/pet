"""WE 32-4 variant: what if the three reactor products and the first FDG batch
of the week are processed on the SAME morning (one shared cell)? Compare the
shared-cell peak with the base week of l_i_hotcell."""
import math

import numpy as np
import common as c
import model as m
from homayoun import data

r = c.Report()
hc = c.reg("hotcell_week")
wk = 7.0 / float(data.reg("ch31.allocation")["cycle_fpd"])
act = {"Lu-177": c.ho(26, "demand.Lu_Ch_5_basis.GBq_per_cycle") * wk,
       "I-131": c.ho(26, "demand.I-131_Ch_5_basis.GBq_per_cycle") * wk,
       "Cu-64": c.ho(26, "demand.Cu-64_Ch_5_basis.GBq_per_cycle") * wk}
f0 = 6 + float(hc["fdg_eob_to_cell_min"]) / 60
A_f = float(hc["fdg_batch_GBq_EOB"]) * math.exp(-c.lam("F-18") * float(hc["fdg_eob_to_cell_min"]) * 60.0)   # on arrival
ent = [(f0, f0 + float(hc["fdg_cell_hours"]), A_f * 1e9, "F-18")]
for n, t0, hrs in (("Lu-177", 9, 8), ("I-131", 9, 8), ("Cu-64", 8, 6)):
    ent.append((t0, t0 + hrs, act[n] * 1e9, n))
th = np.union1d(np.arange(0.0, 24.0, 0.1), [e[0] for e in ent])
# [start: sum]
A = m.inventory(th * 3600.0,
                [(a * 3600, b * 3600, x, n) for a, b, x, n in ent], c.lam)
G = np.array([c.gamma_K(e[3]) for e in ent])
K = (A * G).sum(axis=1) / 1e12
Tot = A.sum(axis=1) / 1e9
# [end: sum]
i = int(np.argmax(K)); j = int(np.argmax(Tot))
k9 = int(np.argmin(abs(th - 9.0)))
r.line("Gy/h at 1 m at each arrival")
rows = [[h, *(A[int(np.argmin(abs(th - h)))] * G / 1e12), K[int(np.argmin(abs(th - h)))]] for h in (f0, 8.0, 9.0)]
r.table(["hour", "F-18", "Lu-177", "I-131", "Cu-64", "sum"], rows, [".2f"] + [".3e"] * 5)
r.kv("kerma yardstick at the activity peak, hour 9", K[k9], ".3e", "Gy/h")
r.kv("  of which F-18 / Lu-177 / I-131 / Cu-64, GBq", " / ".join(f"{A[k9, q]/1e9:.2f}" for q in range(4)))
r.kv("same-morning peak activity", Tot[j], ".2f", "GBq")
r.kv("  at hour", th[j], ".1f")
r.kv("same-morning peak kerma yardstick", K[i], ".3e", "Gy/h")
r.kv("  at hour", th[i], ".1f")
r.kv("base-week peak (FDG alone, lesson i)", float(np.max((A[:, 0] * G[0]) / 1e12)), ".3e", "Gy/h")
r.kv("same-morning peak / FDG alone", K[i] / float(np.max((A[:, 0] * G[0]) / 1e12)), ".3f")
base = c.printed("companion/ch32/expected/l_i_hotcell.txt", "peak total activity")
r.kv("base-week peak activity (lesson i)", base, ".2f", "GBq")
r.kv("same-morning / base-week GBq peak", Tot[j] / base, ".3f")
r.save(c.out("we4_hotcell"))
