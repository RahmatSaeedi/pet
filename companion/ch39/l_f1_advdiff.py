"""Lesson f1/f2: the vertical diffusion equation with a reflecting ground,
solved by finite differences and compared with the Gaussian-plus-image
formula.  c_tau = K c_zz on 0<z<Ztop, no-flux at both ends, unit mass
released at z = H; tau = x/u.  Crank-Nicolson, four implicit-Euler start
steps (Rannacher), cell-centred finite volumes.  The exact answer is known,
so the printed error is the ERROR, and its ratio between grids is the
convergence order."""
import math

import numpy as np
from scipy.linalg import solve_banded

from common import Report
import common as c


def solve(K, H, tau, ztop, nz, nt):
    dz = ztop / nz
    z = (np.arange(nz) + 0.5) * dz
    cc = np.zeros(nz)
    x = H / dz - 0.5                            # unit mass shared by the two
    i = int(math.floor(x))                      # cells that straddle z = H
    w = x - i
    cc[i] = (1.0 - w) / dz
    cc[i + 1] = w / dz
    r = K / dz ** 2
    ab_cn = np.zeros((3, nz))
    def mats(theta, dt):
        ab = np.zeros((3, nz))
        ab[1, :] = 1 + theta * dt * 2 * r
        ab[0, 1:] = -theta * dt * r
        ab[2, :-1] = -theta * dt * r
        ab[1, 0] -= theta * dt * r
        ab[1, -1] -= theta * dt * r
        return ab
    def lap(u):
        out = -2 * u
        out[1:] += u[:-1]
        out[:-1] += u[1:]
        out[0] += u[0]
        out[-1] += u[-1]
        return r * out
    dt = tau / nt
    ab = mats(1.0, dt / 2)
    for _ in range(2):                          # 4 half steps backward Euler
        cc = solve_banded((1, 1), ab, cc)
        cc = solve_banded((1, 1), ab, cc)
    nt -= 2
    ab = mats(0.5, dt)
    for _ in range(nt):
        cc = solve_banded((1, 1), ab, cc + 0.5 * dt * lap(cc))
    return z, cc


def exact(z, K, H, tau):
    s2 = 2.0 * K * tau
    return (np.exp(-(z - H) ** 2 / (2 * s2)) + np.exp(-(z + H) ** 2 / (2 * s2))) \
        / math.sqrt(2.0 * math.pi * s2)


r = Report()
K, H, tau, ztop = 10.0, 30.0, 20.0, 400.0           # m2/s, m, s (sigma_z = 20 m)
sz = math.sqrt(2.0 * K * tau)
r.line("Vertical diffusion with reflecting ground (finite volume, CN)")
r.kv("K_z", K, ".3g", "m2/s")
r.kv("sigma_z = sqrt(2 K tau)", sz, ".4f", "m")
r.line()
rows = []
prev = None
for nz in (200, 400, 800, 1600):
    z, cn = solve(K, H, tau, ztop, nz, 8 * nz // 4 + 40)
    ex = exact(z, K, H, tau)
    g_num, g_ex = cn[0], ex[0]
    err = g_num / g_ex - 1.0
    mass = cn.sum() * (ztop / nz)
    rows.append([nz, ztop / nz, g_num, g_ex, err, mass, (prev / err) if prev else float("nan")])
    prev = err
r.table(["cells", "dz m", "ground num", "ground exact", "rel err", "mass", "err ratio"],
        rows, ["d", ".3f", ".6e", ".6e", ".2e", ".8f", ".3g"])
r.line("dt is refined with dz (nt = 2 nz + 40): error ratio ~4 means O(h^2)")
c.save(r, "l_f1_advdiff")
