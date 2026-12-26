"""Lesson g4: the mixing lid.  The image sum against the well-mixed limit and
the distance where sigma_z reaches the lid, for the classes that have a lid."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

H = 30.0
r = Report()
rows = []
mh = c.reg("stability.mixing_height")
for cls in "BCDEF":
    L = mh[cls]
    u10, p = ch.met(cls)
    u = m.power_law_wind(u10, H, p)
    for x in (300., 1000., 3000., 10000.):
        sy, sz = (float(v) for v in ch.sigmas(cls, x))
        free = float(m.chi_q_ground(u, H, sy, sz))
        lid = float(m.plume_lid(1.0, u, 0.0, 0.0, H, sy, sz, L))
        well = m.well_mixed_chi_q(u, sy, L)
        rows.append([cls, x, sz / L, lid / free, lid / well])
r.table(["class", "x m", "sz/L", "lid/free", "lid/well-mixed"], rows,
        ["s", ".0f", ".3f", ".4f", ".4f"])
r.line("lid/free: ground chi/Q of the lid-bounded plume over the free plume")
r.line("lid/well-mixed -> 1 once sz >> L; class A has no teaching wind")
r.line()
# the image sum converges fast: number of images
sy, sz = (float(v) for v in ch.sigmas("D", 3000.0))
u10, p = ch.met("D"); u = m.power_law_wind(u10, H, p)
vals = [float(m.plume_lid(1.0, u, 0.0, 0.0, H, sy, sz, mh["D"], nimg=n)) for n in (0, 1, 2, 4, 6)]
r.line("class D, 3 km: chi/Q for 0,1,2,4,6 image pairs:")
r.line("  " + "  ".join(f"{v:.6e}" for v in vals[:3]))
r.line("  " + "  ".join(f"{v:.6e}" for v in vals[3:]))
c.save(r, "l_g4_lid")
