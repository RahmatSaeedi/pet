"""Lesson h-pipe: Chezy and Manning, pipe diameter for a design flow, partial-depth
flow and velocity, choice of a commercial size."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

PI = c.R("pipes")
RF = c.R("rainfall")
V = c.V()
n, S = PI["manning_n"], PI["slope"]
r = Report()
r.kv("Manning n", n, ".3f")
r.kv("slope S", S, ".4f")
r.kv("constant 4^(5/3)/pi", 4.0 ** (5.0 / 3.0) / math.pi, ".5f")
r.line()
r.line("  branch   Q m3/s   D req m   size mm   Q full   V full m/s   fill %")
sizes = PI["diameters_mm"]
tab = {}
for nm, Q in (("site collector", V["Q_site"]), ("apron branch", 0.9 * m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], 10.0) * 900.0 / 1.0e4 / 360.0)):
    D = m.manning_full_D(Q, n, S)
    Dn = min((s for s in sizes if s / 1000.0 >= D), default=None)
    Dn_m = Dn / 1000.0
    Qf = m.manning_full_Q(Dn_m, n, S)
    Vf = Qf / (math.pi * Dn_m ** 2 / 4)
    # depth at which this Q flows
    lo, hi = 1e-4, Dn_m
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if m.manning_partial(Dn_m, n, S, mid)[0] < Q:
            lo = mid
        else:
            hi = mid
    y = 0.5 * (lo + hi)
    Qp, Vp = m.manning_partial(Dn_m, n, S, y)
    tab[nm] = (Q, D, Dn, Qf, Vf, y / Dn_m, Vp)
    r.line(f"  {nm[:6]:<7}  {Q:7.4f}   {D:7.4f}   {Dn:7d}   {Qf:7.4f}   {Vf:8.3f}    {100 * y / Dn_m:5.1f}")
r.line()
r.line("circular pipe D = 0.750 m: flow and velocity relative to full")
r.line("  y/D     Q/Qfull   V/Vfull")
D75 = 0.75
Qf75 = m.manning_full_Q(D75, n, S)
Vf75 = Qf75 / (math.pi * D75 ** 2 / 4)
for yd in (0.1, 0.25, 0.5, 0.75, 0.82, 0.9, 1.0):
    q, v = m.manning_partial(D75, n, S, yd * D75)
    r.line(f"  {yd:4.2f}   {q / Qf75:8.4f}  {v / Vf75:8.4f}")
# maximum of Q/Qfull over depth
ys = np.linspace(0.5, 1.0, 5001) * D75
qq = np.array([m.manning_partial(D75, n, S, y)[0] for y in ys])
k = int(np.argmax(qq))
r.kv("maximum Q / Qfull", qq[k] / Qf75, ".5f")
r.kv("at y/D", ys[k] / D75, ".4f")
r.kv("half full: R = D/4 so V/Vfull", m.manning_partial(D75, n, S, D75 / 2)[1] / Vf75, ".6f")
# feedback: the time of concentration assumed 1.5 m/s in the pipe; the sized pipe runs faster
r.line()
r.line("feedback of the sized pipe on the design flow (site network 350 m)")
Cw = sum(f * k for f, k in zip(RF["area_share"], RF["runoff_C"]))
Asite = c.hv(43, "space.site_area")
fb = {}
for lab, vp in (("assumed 1.5 m/s", PI["network_velocity_m_s"]), ("full-pipe velocity", tab["site collector"][4])):
    tp = PI["network_length_m"] / vp / 60.0
    tc = 7.0
    for _ in range(300):
        tc = m.sheet_tc_min(RF["sheet_n"], RF["sheet_L_m"], RF["sheet_S"], m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], tc)) + tp
    ic = m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], tc)
    fb[lab] = (tp, tc, ic, m.rational_Q(Cw, ic, Asite))
    r.line(f"  {lab:<20} t_pipe {tp:6.3f}  tc {tc:6.3f} min  i {ic:8.3f}  Q {fb[lab][3]:.4f}")
r.kv("Q(full-pipe velocity) / Q(assumed)", fb["full-pipe velocity"][3] / fb["assumed 1.5 m/s"][3], ".4f")
r.save(c.out("l_h_pipe"))
c.publish(D_site=tab["site collector"][1], size_site_mm=tab["site collector"][2], Qfull_site=tab["site collector"][3], Vfull_site=tab["site collector"][4],
          fill_site=tab["site collector"][5], D_apron=tab["apron branch"][1], size_apron_mm=tab["apron branch"][2], Q_apron_10min=tab["apron branch"][0],
          Qmax_ratio=qq[k] / Qf75, ymax_ratio=ys[k] / D75, Vfull_75=Vf75, Qfull_75=Qf75, Q_feedback_ratio=fb["full-pipe velocity"][3] / fb["assumed 1.5 m/s"][3], tc_feedback=fb["full-pipe velocity"][1])
