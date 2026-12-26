"""Lesson d-dist: stress under loads: Boussinesq, circle, strip, rectangle, 2:1."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
q = 100.0
r.line("uniform circular load q = 100 kPa, radius a = 3 m: centre stress against depth")
r.line("  z m   closed form   numeric (ring sum)   z/a")
vals = {}
for z in (0.5, 1.0, 2.0, 3.0, 6.0, 12.0):
    cf = m.circle_center(q, 3.0, z)
    num = m.circle_numeric(q, 3.0, z, 400)
    vals[z] = (cf, num)
    r.line(f"  {z:4.1f}  {cf:11.4f}  {num:14.4f}       {z / 3.0:5.2f}")
r.line()
r.line("strip of width B = 2 m, q = 100 kPa, centre line")
r.line("  z m   closed form   quad          2:1 method")
for z in (0.5, 1.0, 2.0, 4.0, 8.0):
    cf = m.strip_center(q, 2.0, z)
    nm = m.strip_numeric(q, 2.0, z)
    r.line(f"  {z:4.1f}  {cf:11.4f}  {nm:11.4f}   {q * 2.0 / (2.0 + z):10.4f}")
r.line()
r.line("rectangle 20 x 30 m raft, q = 100 kPa, centre")
a_eq = math.sqrt(20.0 * 30.0 / math.pi)
r.kv("equivalent circle radius", a_eq, ".4f", "m")
r.line("  z m   rectangle   2:1       equiv circle")
for z in (3.0, 6.0, 9.0, 15.0, 30.0):
    rc = m.rect_center(q, 20.0, 30.0, z)
    r.line(f"  {z:4.1f}  {rc:9.4f}  {m.two_to_one(q, 20.0, 30.0, z):8.4f}  {m.circle_center(q, a_eq, z):10.4f}")
rc9 = m.rect_center(q, 20.0, 30.0, 9.0)
r.kv("check: z -> 0 limit of the rectangle", m.rect_center(q, 20.0, 30.0, 0.02), ".4f", "kPa")
r.save(c.out("l_d_dist"))
c.publish(circle_cf_z2=vals[2.0][0], circle_num_z2=vals[2.0][1], strip_z1=m.strip_center(q, 2.0, 1.0),
          strip_num_z1=m.strip_numeric(q, 2.0, 1.0), rect_z9=rc9, rect_circle_z9=m.circle_center(q, a_eq, 9.0),
          rect_2to1_z9=m.two_to_one(q, 20.0, 30.0, 9.0))
