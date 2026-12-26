"""Check against printed responses to the El Centro 1940 record.
Usage: python elcentro.py <path of elcentro.dat>. The record is not part of the book,
so run_all.py does not run this file; its output is expected/elcentro.txt."""
import math
import sys

import numpy as np

import common as c
import model as m
import story as s
from homayoun.report import Report

P = c.R("published_elcentro")
D = np.loadtxt(sys.argv[1])
dt, a = 0.02, D[:, 1] * c.G
r = Report()
r.line(f"record: {len(a)} samples, step {dt} s, peak {np.abs(D[:, 1]).max():.5f} g")
u, _ = m.sdof_history(a, dt, 2 * math.pi / P["sdof_T_s"], P["sdof_zeta"])
r.line(f"oscillator T 1 s, damping 0.02: peak {np.abs(u).max():.5f} m   printed {P['sdof_u_m']:.5f} m")
M, K = m.shear_matrices(P["m_kg"], P["k_N_m"])
w, ph = m.modes(M, K)
g, _ = m.participation(M, ph)
h = [m.sdof_history(a, dt, w[i], P["zeta"])[0] for i in range(2)]
x = sum(np.outer(ph[:, i] * g[i], h[i]) for i in range(2))
V = P["k_N_m"][0] * x[0] / 1e3
r.line(f"two storeys: w {w[0]:.3f} {w[1]:.3f} rad/s")
r.line(f"  top displacement {np.abs(x[1]).max():.4f} m   printed {P['u_top_m']} m")
r.line(f"  base shear       {np.abs(V).max():.3f} kN  printed {P['V_kN']} kN")
Sd = [np.abs(q).max() for q in h]
r.line(f"  root of sum of squares: {math.hypot(*[ph[1, i] * g[i] * Sd[i] for i in range(2)]):.4f} m  {math.hypot(*[P['k_N_m'][0] * ph[0, i] * g[i] * Sd[i] / 1e3 for i in range(2)]):.2f} kN   printed {P['u_srss_m']} m {P['V_srss_kN']} kN")
r.line("printed spectrum values: 0.153 m at 1 s and 0.0645 m at 0.5 s (same source)")
for T in (0.49, 0.50, 0.99, 1.00):
    r.line(f"  T {T:.2f} s: {np.abs(m.sdof_history(a, dt, 2 * math.pi / T, 0.02)[0]).max():.4f} m")
ti = np.arange(0, D[-1, 0], 0.005)
fine = np.interp(ti, D[:, 0], a)
r.line(f"  T 1.00 s, step 0.005 s: {np.abs(m.sdof_history(fine, 0.005, 2 * math.pi, 0.02)[0]).max():.4f} m")
b = a * s.A0 * c.G / np.abs(a).max()
f = s.floors(b, dt)
r.line(f"same record scaled to {s.A0:.4f} g, book building and 4 Hz box:")
for n, y in (("ground 4 Hz", s.peak(b, dt)), ("roof rigid", s.pga(f[2])), ("roof 4 Hz", s.peak(f[2], dt))):
    r.line(f"  {n:<12} {y:.3f} g   linear {s.bolts(y)[2]:.3f}  ellipse {s.bolts(y)[3]:.3f}")
c.publish(elc_u=np.abs(u).max(), elc_top=np.abs(x[1]).max(), elc_V=np.abs(V).max())
r.save(c.out("elcentro"))
