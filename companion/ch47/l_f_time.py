"""Lesson f-time: Terzaghi's one-dimensional consolidation: series, finite
differences, degree of consolidation against time."""
import math

import common as c
import model as m
from homayoun.report import Report

S = c.R("settlement")
L = c.R("soil_layers")
cv = S["cv_m2_per_yr"]
H = (L["bottom_m"][2] - L["top_m"][2]) / 2.0  # double drainage
V = c.V()
Sc = V["Sc_n12"]
r = Report()
r.line("average degree of consolidation: series, sqrt law and finite differences")
r.line("   Tv      U series   U = sqrt(4Tv/pi)   U FD (nz=100)  FD - series")
rows = {}
for Tv in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    Us = m.u_avg_series(Tv)
    Ua = math.sqrt(4 * Tv / math.pi)
    _, _, Uf = m.consolidation_fd(Tv, 100)
    rows[Tv] = (Us, Uf)
    r.line(f"  {Tv:5.2f}   {Us:8.5f}   {min(Ua, 9.99999):10.5f}      {Uf:9.5f}    {Uf - Us:+.2e}")
r.line()
for Uq in (0.5, 0.9, 0.95):
    r.kv(f"Tv for U = {Uq}", m.tv_for_u(Uq), ".5f")
r.line()
r.kv("drainage path H_dr (double drainage)", H, ".2f", "m")
r.kv("cv", cv, ".2f", "m2/yr")
for Uq in (0.5, 0.9):
    r.kv(f"time to U = {Uq}", m.tv_for_u(Uq) * H * H / cv, ".4f", "yr")
r.kv("same t90 if only the top drained (H = 6 m)", m.tv_for_u(0.9) * 36.0 / cv, ".3f", "yr")
r.line()
r.line("settlement of the clay against time (total %.1f mm, n = 12)" % (1000 * Sc))
r.line("  t yr    Tv      U        S(t) mm")
for t in (0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0):
    Tv = cv * t / (H * H)
    U = m.u_avg_series(Tv)
    r.line(f"  {t:5.2f}  {Tv:6.3f}  {U:7.4f}  {1000 * U * Sc:9.2f}")
r.line()
r.line("excess pore pressure u/u0 at Tv = 0.2 (series, FD), Z = z/H from drained face")
Z, u, U = m.consolidation_fd(0.2, 100)
for zz in (0.1, 0.25, 0.5, 0.75, 1.0):
    k = int(round(zz * 100))
    r.line(f"  Z = {zz:4.2f}   {m.u_excess_series(zz, 0.2):9.5f}   {u[k]:9.5f}")
t90 = m.tv_for_u(0.9) * H * H / cv
r.save(c.out("l_f_time"))
c.publish(Tv90=m.tv_for_u(0.9), Tv50=m.tv_for_u(0.5), t90_yr=t90, t50_yr=m.tv_for_u(0.5) * H * H / cv, t90_single_yr=m.tv_for_u(0.9) * 36.0 / cv,
          U_series_0p2=rows[0.2][0], U_fd_0p2=rows[0.2][1], U_series_1=rows[1.0][0], U_fd_1=rows[1.0][1], U_series_0p05=rows[0.05][0],
          U_fd_0p05=rows[0.05][1], S_1yr=m.u_avg_series(cv * 1.0 / (H * H)) * Sc, U_1yr=m.u_avg_series(cv / (H * H)),
          S_5yr=m.u_avg_series(cv * 5.0 / (H * H)) * Sc, U_5yr=m.u_avg_series(cv * 5.0 / (H * H)))
