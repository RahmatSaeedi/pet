"""Lesson f5: reading the plume: ground centreline chi/Q against distance, the
maximum of each class, the closed form for a fixed sigma ratio."""
import math

import numpy as np

import chain as ch
import common as c
from common import Report, m

g = c.reg("stack.geometry")
H0 = 34.0
xs = np.geomspace(50.0, 30000.0, 6001)
r = Report()
r.line("Effective height %.0f m in every class; wind at 30 m" % H0)
rows = []
for cls in "BCDEF":
    u10, p = ch.met(cls)
    u = m.power_law_wind(u10, g["stack_height_m"], p)
    sy, sz = ch.sigmas(cls, xs)
    chi = m.chi_q_ground(u, H0, sy, sz)
    k = int(np.argmax(chi))
    q = float(np.gradient(np.log(sy), np.log(sz))[k])
    rows.append([cls, u, xs[k], float(sz[k]), H0 / math.sqrt(1 + q), chi[k],
                 m.chi_q_max_value(u, H0, float(sy[k] / sz[k]))])
r.table(["class", "u", "x_max", "sz(x_max)", "H/sqrt(1+q)", "chi/Q max", "2/(e pi u H2) sz/sy"], rows,
        ["s", ".2f", ".0f", ".1f", ".1f", ".3e", ".3e"])
r.line("grid spacing 0.1 %; q = d ln sigma_y / d ln sigma_z at the maximum")
r.line()
r.line("class D, stack of the chapter")
rows = []
for x in c.reg("dose_model.receptors")["distances_m"] + [10000.0]:
    cq, u, H = ch.chi_q_at("D", x, "vented")
    sy, sz = (float(v) for v in ch.sigmas("D", x))
    rows.append([x, sy, sz, H, math.exp(-0.5 * (H / sz) ** 2), 1 / (math.pi * u * sy * sz), cq])
r.table(["x m", "sigma_y", "sigma_z", "H", "exp", "1/(pi u sy sz)", "chi/Q"], rows,
        ["g", ".1f", ".1f", ".2f", ".4f", ".3e", ".3e"])
r.line("u = %.3f m/s" % u)
r.line()
r.line("height of the maximum against H, class D, same wind")
rows = []
for H in (20.0, 34.0, 44.0, 68.0):
    sy, sz = ch.sigmas("D", xs)
    chi = m.chi_q_ground(u, H, sy, sz)
    k = int(np.argmax(chi))
    rows.append([H, xs[k], chi[k]])
r.table(["H", "x_max", "chi/Q max"], rows, ["g", ".0f", ".3e"])
c.save(r, "l_f5_read")
