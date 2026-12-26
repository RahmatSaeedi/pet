"""Lesson i-wheel: wheel load, contact area, stress spreading, thickness from the
inverse of the circle formula, repeated-load damage."""
import math

import common as c
import model as m
from homayoun.report import Report

P = c.R("pavement")
plug = c.hv(44, "route.plug_mass_t")
M_t = P["transporter_mass_t"] + plug
W = M_t * 1000.0 * 9.81 / 1000.0
axle = P["axle_share_max"] * W
wheel = axle / P["wheels_per_axle"]
p = P["tyre_pressure_kPa"]
Ac = wheel / p
a = math.sqrt(Ac / math.pi)
r = Report()
r.kv("transporter empty", P["transporter_mass_t"], ".1f", "t")
r.kv("plug mass read from Chapter 44", plug, ".4f", "t")
r.kv("total mass", M_t, ".4f", "t")
r.kv("weight W", W, ".3f", "kN")
r.kv("heaviest axle (40 %)", axle, ".3f", "kN")
r.kv("wheel load (2 wheels per axle)", wheel, ".3f", "kN")
r.kv("tyre pressure", p, ".0f", "kPa")
r.kv("contact area P/p", Ac, ".5f", "m2")
r.kv("equivalent circle radius a", a, ".5f", "m")
r.line()
r.line("stress under the wheel centre: circle formula and the 2:1 rule")
r.line("   z m    Boussinesq circle   as fraction of p")
for z in (0.1, 0.2, 0.3, 0.45, 0.6, 0.9, 1.2):
    s = m.circle_center(p, a, z)
    r.line(f"  {z:5.2f}   {s:12.3f}        {s / p:9.5f}")
q_all = P["subgrade_allow_kPa"]
zreq = m.sigma_inverse_circle(p, a, q_all)
r.line()
r.kv("allowable subgrade stress (teaching)", q_all, ".1f", "kPa")
r.kv("depth where the circle formula gives that stress", zreq, ".4f", "m")
r.kv("check: stress at that depth", m.circle_center(p, a, zreq), ".4f", "kPa")
# 2:1 on a circular patch of equal area (square side s = sqrt(Ac))
side = math.sqrt(Ac)
z21 = side * (math.sqrt(p / q_all) - 1.0)
r.kv("2:1 rule on a square of equal area: depth for the same stress", z21, ".4f", "m")
r.kv("ratio 2:1 / circle formula", z21 / zreq, ".4f")
r.line()
m_ = P["damage_exponent"]
ref = P["reference_axle_kN"]
dmg = m.damage_ratio(axle, ref, m_)
passes = P["passes_per_week"] * 52 * P["years"]
r.kv("damage exponent (assumed)", m_, ".1f")
r.kv("damage per pass relative to the reference axle", dmg, ".4f")
r.kv("passes in %d years" % P["years"], passes, ".0f")
r.kv("equivalent reference-axle passes", dmg * passes, ".1f")
r.line("sensitivity of the damage ratio to the axle load")
for f in (0.8, 0.9, 1.0, 1.1, 1.2):
    r.line(f"  axle x {f:3.1f}: damage x {f ** m_:7.4f}")
r.kv("a 10 % heavier axle with exponent 4", 1.1 ** 4.0, ".4f")
r.save(c.out("l_i_wheel"))
c.publish(M_total_t=M_t, W_kN=W, axle_kN=axle, wheel_kN=wheel, A_contact=Ac, a_wheel=a, z_req=zreq, z_req_21=z21, damage_pass=dmg, passes=passes,
          esal_total=dmg * passes, plug_read=plug, stress_at_0p6=m.circle_center(p, a, 0.6))
