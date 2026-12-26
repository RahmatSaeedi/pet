"""WE 22-1 (A): decay power vs time after the Ch 14 cycle."""
import numpy as np

import common as c
import model as m
import we_common as w
from homayoun.report import Report

hist = c.load_csv("history")
r = Report()
r.line(f"WE 22-1: decay power after {w.cyc['fpd']:.2f} FPD at {w.P0/1e6:.0f} MW")
r.kv("operating time T", w.T1, ".4e", "s")
rows = []
for lab, t in [("10 s", 10.0), ("1 min", 60.0), ("1 h", 3600.0), ("1 d", 86400.0),
               ("1 week", 604800.0)]:
    ww = float(m.way_wigner_ratio(t, w.T1))
    s_ = float(np.exp(np.interp(np.log(t), np.log(hist[1:, 0]), np.log(hist[1:, 2]))))
    g_ = float(w.ratio([t])[0])
    rows.append([lab, ww, ww * w.P0 / 1e3, s_, g_, g_ * w.P0 / 1e3])
r.table(["t", "WW", "WW kW", "summation", "+actinides", "kW"], rows,
        ["", ".5f", ".1f", ".5f", ".5f", ".1f"])
r.line("(summation: fission products only; +actinides: groups + U-239/Np-239)")
r.save(c.out("we1_decay"))
