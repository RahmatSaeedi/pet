"""Lesson f3: the continuous plume.  Mass conservation of the Gaussian-plus-
image formula by quadrature over a cross-section, with the quadrature error
estimated from three resolutions (the crosswind and vertical integrals are
smooth: Gauss-Legendre on [-6 sigma, 6 sigma])."""
import math

import numpy as np

import common as c
from common import Report, m

cls, x, H, u = "D", 300.0, 30.0, 5.0
sy, sz = (float(v) for v in m.briggs_sigma(c.reg("dispersion_briggs.open_country")[cls], x))
r = Report()
r.line("Flux through the plane x = 300 m, class D, H = 30 m, u = 5 m/s")
r.kv("sigma_y", sy, ".3f", "m")
r.kv("sigma_z", sz, ".3f", "m")
rows = []
for n in (8, 16, 32, 64):
    xs, ws = np.polynomial.legendre.leggauss(n)
    ys = 6 * sy * xs; wy = 6 * sy * ws
    zs = 0.5 * (H + 8 * sz) * (xs + 1.0); wz = 0.5 * (H + 8 * sz) * ws   # 0..H+8sz
    Y, Z = np.meshgrid(ys, zs)
    C = m.plume(1.0, u, Y, Z, H, sy, sz)
    flux = u * np.sum(C * np.outer(wz, wy))
    rows.append([n, flux, flux - 1.0])
r.table(["nodes/axis", "u * integral", "minus 1"], rows, ["d", ".12f", ".2e"])
r.line("exact value is 1: the formula carries unit mass per unit time")
ex = m.chi_q_ground(u, H, sy, sz)
r.kv("ground centreline chi/Q", ex, ".5e", "s/m3")
r.kv("same without the image term (no ground)", float(m.plume(1.0, u, 0.0, 0.0, H, sy, sz)) / 2.0,
     ".5e", "s/m3")
r.kv("ground doubling: image / direct", 2.0, ".1f")
c.save(r, "l_f3_plume")
