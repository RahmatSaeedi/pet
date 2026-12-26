"""Lesson e-spectrum: building the response spectrum of the synthetic record."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

t, a, dt = c.motion()
G = c.G
per = np.logspace(math.log10(0.02), math.log10(3.0), 60)
sp = {z: m.response_spectrum(a, dt, per, z) for z in (0.02, 0.05, 0.10)}
S = sp[0.05]
r = Report()
r.kv("peak ground acceleration (Ch 42)", c.PGA_G, ".4f", "g")
r.kv("record check: max |a|", float(np.max(np.abs(a))) / G, ".4f", "g")
r.kv("duration, samples", len(a), "d")
r.line()
r.line("zeta = 0.05.  Sd mm, Sv m/s = w Sd, Sa g = w^2 Sd / g, true peak abs. acc.")
r.line("  T s    f Hz     Sd mm     Sv m/s    Sa g    abs g   Sa/PGA")
for T_ in (0.02, 0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0):
    T = per[np.argmin(np.abs(per - T_))]
    row = S[np.argmin(np.abs(per - T_))]
    r.line(f"{T:6.3f} {1/T:7.2f} {row[1]*1000:9.3f} {row[2]:9.4f} {row[3]/G:7.4f} {row[4]/G:7.4f} {row[3]/G/c.PGA_G:7.3f}")
i = int(np.argmax(S[:, 3]))
r.line()
r.kv("peak Sa at period", per[i], ".3f", "s")
r.kv("peak Sa", S[i, 3] / G, ".4f", "g")
r.kv("amplification peak Sa / PGA", S[i, 3] / G / c.PGA_G, ".4f")
r.kv("Sa at the shortest period (rigid)", S[0, 3] / G, ".4f", "g")
r.kv("true abs. acc. / pseudo Sa, max over T", float(np.max(S[:, 4] / S[:, 3])), ".4f")
r.kv("true abs. acc. / pseudo Sa, min over T", float(np.min(S[:, 4] / S[:, 3])), ".4f")
r.line()
w_ = 2 * math.pi / 0.3
r.kv("Sd(0.3 s), run again", m.sdof_peaks(a, dt, w_, 0.05)[0] * 1000, ".5f", "mm")
write_csv("diagrams/data/ch45-spectrum.csv", ["T", "Sa02", "Sa05", "Sa10"],
          [[sp[0.05][k, 0], sp[0.02][k, 3] / G, sp[0.05][k, 3] / G, sp[0.10][k, 3] / G] for k in range(len(per))])
r.save(c.out("l_spec"))
np.save(c.CACHE + "/_spec05.npy", S)
c.publish(spec_peak_sa_g=S[i, 3] / G, spec_peak_T=per[i], spec_amp=S[i, 3] / G / c.PGA_G, spec_rigid_g=S[0, 3] / G,
          spec_abs_over_pseudo_max=float(np.max(S[:, 4] / S[:, 3])), spec_abs_over_pseudo_min=float(np.min(S[:, 4] / S[:, 3])))
