"""Published worked example (ALADDIN page, Univ. of Maryland) recomputed with model.py."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

P = c.R("published_frame")
r = Report()
M, K = m.shear_matrices(P["m_kg"][::-1], [1e3 * x for x in P["k_kN_m"][::-1]])
w, ph = m.modes(M, K)
gam, me = m.participation(M, ph)
r.line("four-storey shear frame: printed value | this book")
for i in range(3):
    r.line(f" mode {i + 1}  w2  {P['w2'][i]:8.1f} | {w[i] ** 2:9.3f} 1/s2   T {P['T_s'][i]:.4f} | {2 * math.pi / w[i]:.4f} s")
    r.line(f"         V {P['V_N'][i]:9.1f} | {gam[i] ** 2 * P['sa_m_s2'][i]:9.1f} N")
V = np.array([gam[i] ** 2 * P["sa_m_s2"][i] for i in range(3)])
r.line(f" root-sum-square base shear {P['V_srss_N']:.0f} | {np.sqrt((V ** 2).sum()):.1f} N")
r.line(f" absolute sum               {P['V_abs_N']:.0f} | {V.sum():.1f} N")
c.publish(ald_w1sq=w[0] ** 2, ald_T1=2 * math.pi / w[0], ald_srss=np.sqrt((V ** 2).sum()), ald_abs=V.sum())
r.save(c.out("l_valid"))
