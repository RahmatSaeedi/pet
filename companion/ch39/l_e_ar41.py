"""Lesson e: routine Ar-41 release.  Production rate read from Chapter 32
(section_integrated, preferred; axis_disc shown only to be rejected)."""
import math

import common as c
from common import Report, m

R = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")["value"]
Rd = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.axis_disc")["value"]
lam = math.log(2.0) / c.ch32("ar41.half_life")["value"]
hall = c.reg("ar41.hall")
V = hall["volume_m3"]
v = hall["vent_rate_per_h"] / 3600.0
r = Report()
r.line("Ar-41 in a ventilated volume (production read from Chapter 32)")
r.kv("production rate, integrated", R, ".4e", "1/s")
r.kv("production rate, axis disc", Rd, ".4e", "1/s")
r.kv("disc / integrated - 1", Rd / R - 1.0, ".4f")
r.kv("decay constant", lam, ".4e", "1/s")
r.kv("ventilation v", v, ".4e", "1/s")
r.line()
A = m.box_activity(R, lam, v, 1e9)
Q = m.box_release_rate(R, lam, v)
r.kv("steady activity in the volume", A, ".4e", "Bq")
r.kv("concentration in the volume", A / V, ".4e", "Bq/m3")
r.kv("release rate through ventilation", Q, ".4e", "Bq/s")
r.kv("release per year (8000 h)", Q * 8000 * 3600, ".4e", "Bq")
r.kv("fraction of produced atoms that decay inside", v and lam / (lam + v), ".4f")
r.kv("fraction vented before decaying", v / (lam + v), ".4f")
r.line()
Qd = m.box_release_rate(Rd, lam, v)
r.kv("release if the disc value were used", Qd, ".4e", "Bq/s")
r.kv("hours to 95 % of saturation", -math.log(0.05) / (lam + v) / 3600.0, ".3f", "h")
r.kv("time constant 1/(lam + v)", 1 / (lam + v) / 60, ".1f", "min")
r.kv("argon-41 atoms in the hall", A / lam, ".3e")
r.kv("their mass", A / lam * 41 / m.N_A * 1e12, ".1f", "pg")
c.save(r, "l_e_ar41")
