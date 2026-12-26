"""Lesson g2: the building wake.  Adding c A/pi to both variances (A the
building cross-section) and its effect on a ground-level release."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

g = c.reg("stack.geometry")
A = g["building_height_m"] * g["building_width_m"]
add = g["wake_c"] * A / math.pi
r = Report()
r.kv("building cross-section A", A, ".0f", "m2")
r.kv("added variance c A / pi", add, ".2f", "m2")
r.kv("equivalent sigma floor sqrt(c A/pi)", math.sqrt(add), ".3f", "m")
r.line()
rows = []
u = 5.0
for cls in "CDEF":
    for x in (100.0, 300.0, 1000.0):
        sy, sz = (float(v) for v in ch.sigmas(cls, x))
        sye, sze = m.wake_sigmas(sy, sz, A, g["wake_c"])
        bare = m.chi_q_ground(u, 0.0, sy, sz)
        wake = m.chi_q_ground(u, 0.0, sye, sze)
        rows.append([cls, x, sy, sz, sye, sze, bare / wake])
r.table(["class", "x m", "sy", "sz", "sy_e", "sz_e", "bare/wake"], rows,
        ["s", ".0f", ".1f", ".1f", ".1f", ".1f", ".2f"])
r.line("bare/wake = ground chi/Q of the unmodified plume over the wake one")
r.line("(ground release, u = %.1f m/s in both)" % u)
c.save(r, "l_g2_wake")
