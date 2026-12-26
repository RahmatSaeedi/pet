"""Lesson d-mc: Mohr-Coulomb, Ka, Kp, failure-plane angle, and a principal-stress check."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
r = Report()
r.line("  phi deg   Ka       Kp       45+phi/2   sigma1/sigma3 at failure (c=0)")
for phi in (20, 25, 30, 34, 40):
    r.line(f"  {phi:5d}    {m.ka(phi):.4f}   {m.kp(phi):.4f}   {45 + phi / 2:6.1f}      {m.principal_ratio(phi):.4f}")
r.line()
# a stress state at failure: sigma3 = 100 kPa, c = 0, phi = 34; draw the circle numerically
phi, s3 = 34.0, 100.0
s1 = s3 * m.kp(phi)
r.kv("sigma3", s3, ".1f", "kPa")
r.kv("sigma1 = sigma3 Kp", s1, ".3f", "kPa")
cen, rad = (s1 + s3) / 2, (s1 - s3) / 2
r.kv("circle centre", cen, ".3f", "kPa")
r.kv("circle radius", rad, ".3f", "kPa")
# sweep the plane orientation: tau and sigma_n on plane at angle theta from sigma3 plane
th = np.radians(np.linspace(0, 90, 90001))
sn = cen + rad * np.cos(2 * th)
tau = rad * np.sin(2 * th)
ratio = tau / sn
k = int(np.argmax(ratio))
r.kv("max tau/sigma_n over all planes", float(ratio[k]), ".6f")
r.kv("tan(phi)", math.tan(math.radians(phi)), ".6f")
r.kv("plane angle where it occurs", float(np.degrees(th[k])), ".3f", "deg")
r.kv("45 + phi/2", 45 + phi / 2, ".3f", "deg")
r.kv("sin(phi) = radius/centre", rad / cen, ".6f")
r.kv("sin(34 deg)", math.sin(math.radians(phi)), ".6f")
# with cohesion: c' = 5 kPa, phi' = 24 (clay), sigma3' = 100
cc, pp = 5.0, 24.0
s1c = s3 * m.kp(pp) + 2 * cc * math.sqrt(m.kp(pp))
r.line()
r.kv("clay: sigma1' with c'=5, phi'=24, s3'=100", s1c, ".3f", "kPa")
r.kv("Kp(24)", m.kp(pp), ".4f")
# Rankine active thrust on a 5 m smooth wall in sand (phi 34), gamma 17.985 (moist)
g = m.layer_gamma(L, 1, False)
H = 5.0
r.line()
r.kv("active thrust 0.5 Ka gamma H^2 (sand, 5 m)", 0.5 * m.ka(34.0) * g * H * H, ".3f", "kN/m")
r.kv("passive thrust 0.5 Kp gamma H^2", 0.5 * m.kp(34.0) * g * H * H, ".3f", "kN/m")
r.kv("Kp / Ka", m.kp(34.0) / m.ka(34.0), ".3f")
r.save(c.out("l_d_mc"))
c.publish(kp30=m.kp(30.0), ka30=m.ka(30.0), kp34=m.kp(34.0), ka34=m.ka(34.0), mc_ratio_max=float(ratio[k]),
          mc_plane_deg=float(np.degrees(th[k])), s1_clay=s1c, active_thrust_5m=0.5 * m.ka(34.0) * g * H * H)
