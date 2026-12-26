"""Lesson g-dose: air kerma collected while passing a point source: the line
integral of the inverse-square law. Chapter 32 owns the constant."""
import math

import common as c
import model as m
from homayoun.report import Report

P = c.R("route_dose")
gam = c.hv(32, "gammaK.F-18")           # uGy m2 / (MBq h)
A = P["activity_GBq"] * 1000.0          # MBq
v = P["speed_m_s"]
r = Report()
r.kv("Gamma F-18, read from Chapter 32", gam, ".6f", "uGy m2/(MBq h)")
r.kv("source activity", A, ".0f", "MBq")
r.kv("speed", v, ".2f", "m/s")
r.line()
r.line("one pass, closed form pi G A /(b v) for an endless path, against the")
r.line("trapezoid sum over +-2000 m and the arctan form for the same limits:")
r.line("  b m   endless uGy   numeric   arctan    num/arctan-1   num/endless-1")
for b in P["offsets_m"]:
    cl = m.pass_dose_uGy(gam, A, b, v)
    nu = m.pass_dose_numeric(gam, A, b, v, half_len=2000.0, n=800000)
    fin = m.pass_dose_uGy(gam, A, b, v, -2000.0, 2000.0)
    teq = math.pi * b / v
    r.line(f"  {b:3.1f}   {cl:9.4f}   {nu:8.4f}  {fin:8.4f}   {nu / fin - 1:+.1e}      {nu / cl - 1:+.2e}")
r.line("stop-time equivalent pi b / v: " + ", ".join(f"{math.pi * b / v:.2f} s" for b in P["offsets_m"]))
r.line()
r.line("the integral truncated to a finite path: fraction of the infinite-path dose")
r.line("collected within +-x of the closest point (x in units of b):")
for xb in (0.5, 1, 2, 3, 6.31, 10, 30):
    r.line(f"  x = {xb:5.2f} b: {m.frac_within(xb):.4f}")
r.kv("x/b holding 90 % of the dose", math.tan(0.9 * math.pi / 2), ".3f")
r.kv("x/b holding 99 % of the dose", math.tan(0.99 * math.pi / 2), ".2f")
r.line()
b = 2.0
d1 = m.pass_dose_uGy(gam, A, b, v)
d2 = m.pass_dose_uGy(gam, A, b, 2 * v)
r.kv("b=2: dose at v", d1, ".4f", "uGy")
r.kv("b=2: dose at 2v", d2, ".4f", "uGy")
r.kv("b: 1 -> 2 m: ratio of doses", m.pass_dose_uGy(gam, A, 2.0, v) / m.pass_dose_uGy(gam, A, 1.0, v), ".4f")
r.kv("b: 1 -> 2 m: inverse-square ratio", 1.0 / 4.0, ".4f")
# stationary at 1 m for 10 s
stat = gam * A * 10.0 / 3600.0 / 1.0 ** 2
r.kv("standing 10 s at 1 m", stat, ".4f", "uGy")
r.line()
n = P["passes_per_year"]
r.line(f"{n} passes a year (collective over one person):")
for b in P["offsets_m"]:
    r.line(f"  b={b:3.1f} m: {n * m.pass_dose_uGy(gam, A, b, v):9.2f} uGy per year per person")
# two routes: route 1 passes at 1 m and is 20 m shorter; route 2 at 3 m
d_1 = m.pass_dose_uGy(gam, A, 1.0, v)
d_3 = m.pass_dose_uGy(gam, A, 3.0, v)
r.kv("route at 1 m", d_1, ".4f", "uGy")
r.kv("route at 3 m (20 m longer)", d_3, ".4f", "uGy")
r.kv("walking time of the extra 20 m", 20.0 / v, ".2f", "s")
r.kv("dose saved per pass", d_1 - d_3, ".4f", "uGy")
c.publish(dose_pass_2m=d1, dose_pass_1m=d_1, dose_pass_3m=d_3,
          dose_closed_vs_numeric=m.pass_dose_numeric(gam, A, 2.0, v, 2000.0, 800000) / d1 - 1)
r.save(c.out("l_dose"))
