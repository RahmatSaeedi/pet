"""Lesson h-rain: the IDF curve, overland-flow time (kinematic wave: closed form
against finite differences), time-area derivation of the rational method, site peak."""
import math

import common as c
import model as m
from homayoun.report import Report

RF = c.R("rainfall")
PI = c.R("pipes")
a, b, cc = RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"]
A_site = c.hv(43, "space.site_area")
r = Report()
r.line("i = a/(t+b)^c, a = %.0f mm/h, b = %.0f min, c = %.2f" % (a, b, cc))
r.line("  t min   i mm/h   depth mm = i t/60")
for t in (5, 10, 15, 30, 60, 120, 240):
    i = m.idf(a, b, cc, t)
    r.line(f"  {t:5d}  {i:7.2f}   {i * t / 60:8.2f}")
r.line()
# overland flow
n, L, S = RF["sheet_n"], RF["sheet_L_m"], RF["sheet_S"]
r.line("overland flow on 60 m of hardstanding, n = %.3f, S = %.3f" % (n, S))
r.line("  i mm/h   t_e closed form min   FD (nx=200) min   difference")
cmp = {}
for i in (30.0, 60.0, 120.0):
    te = m.sheet_tc_min(n, L, S, i)
    t98, _ = m.kinematic_wave_fd(n, L, S, i, 200, 3600.0)
    cmp[i] = (te, t98 / 60.0)
    r.line(f"  {i:6.1f}   {te:14.4f}        {t98 / 60:12.4f}      {t98 / 60 - te:+.4f}")
r.line()
r.line("FD time to 98 % of equilibrium outflow against nx (i = 60 mm/h)")
r.line("  nx      t98 min    minus closed form")
fdn = {}
for nx in (50, 100, 200, 400):
    t98_, _ = m.kinematic_wave_fd(n, L, S, 60.0, nx, 3600.0)
    fdn[nx] = t98_ / 60.0
    r.line(f"  {nx:4d}   {fdn[nx]:8.4f}   {fdn[nx] - cmp[60.0][0]:+9.4f}")
r.kv("Richardson estimate of the nx -> infinity time (order 1)", 2 * fdn[400] - fdn[200], ".4f", "min")
# fixed point t = t_e(i(t))
t = 5.0
for _ in range(200):
    t = m.sheet_tc_min(n, L, S, m.idf(a, b, cc, t))
r.kv("fixed point t = t_e(i(t))", t, ".4f", "min")
r.kv("i at the fixed point", m.idf(a, b, cc, t), ".3f", "mm/h")
t_pipe = PI["network_length_m"] / PI["network_velocity_m_s"] / 60.0
tc_site = t + t_pipe
for _ in range(200):
    t2 = m.sheet_tc_min(n, L, S, m.idf(a, b, cc, tc_site)) + t_pipe
    if abs(t2 - tc_site) < 1e-12:
        break
    tc_site = t2
r.kv("pipe travel time 350 m at 1.5 m/s", t_pipe, ".4f", "min")
r.kv("site tc = sheet(i(tc)) + pipe (iterated)", tc_site, ".4f", "min")
i_c = m.idf(a, b, cc, tc_site)
r.kv("i at the site tc", i_c, ".3f", "mm/h")
# area weighted C
Cw = sum(f * k for f, k in zip(RF["area_share"], RF["runoff_C"]))
r.line()
r.kv("site area read from Chapter 43", A_site, ".4f", "ha")
r.kv("area-weighted C", Cw, ".4f")
Qp = m.rational_Q(Cw, i_c, A_site)
r.kv("Q = C i A / 360", Qp, ".4f", "m3/s")
r.line()
r.line("time-area: storm of duration d, area fully contributing after tc")
r.line("  d min   i(d)     fraction contributing   Q m3/s")
best = (0, 0)
for d in (2, 4, 6, 8, 10, 12, 15, 20, 30, 60):
    i = m.idf(a, b, cc, d)
    fr = min(d / tc_site, 1.0)
    q = Cw * i * A_site * fr / 360.0
    if q > best[1]:
        best = (d, q)
    r.line(f"  {d:5d}  {i:8.3f}   {fr:12.4f}           {q:8.4f}")
import numpy as np
ds = np.linspace(0.5, 60, 20000)
qs = [Cw * m.idf(a, b, cc, d) * A_site * min(d / tc_site, 1.0) / 360.0 for d in ds]
k = int(np.argmax(qs))
r.kv("peak over a fine grid of durations: d", float(ds[k]), ".3f", "min")
r.kv("peak Q", qs[k], ".5f", "m3/s")
r.kv("tc", tc_site, ".3f", "min")
r.save(c.out("l_h_rain"))
c.publish(i10=m.idf(a, b, cc, 10.0), i60=m.idf(a, b, cc, 60.0), te_sheet_i60=cmp[60.0][0], te_fd_i60=cmp[60.0][1], t_sheet_fixed=t, tc_site=tc_site,
          i_tc=i_c, C_weighted=Cw, A_site_ha=A_site, Q_site=Qp, peak_dur=float(ds[k]), peak_Q_grid=qs[k], i120=m.idf(a, b, cc, 120.0),
          i40=m.idf(a, b, cc, 40.0), fd_nx50=fdn[50], fd_nx100=fdn[100], fd_nx400=fdn[400], fd_rich=2 * fdn[400] - fdn[200], t_pipe=t_pipe, te_cf_i30=cmp[30.0][0], te_fd_i30=cmp[30.0][1], te_cf_i120=cmp[120.0][0], te_fd_i120=cmp[120.0][1])
