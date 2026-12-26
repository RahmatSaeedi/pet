"""Lesson d3: N-16 in the pipe leaving the core: activity per metre of pipe
and the air kerma at 1 m from a straight pipe run, as a LINE source.
Teaching pipe (A-628); the concentration at the core exit is lesson d."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
import common as c

r = c.Report()
lam = c.lam("N-16")
G = c.gamma_K("N-16")
c0 = c.printed("companion/ch32/expected/l_d_n16.txt", "activity per cm3 leaving the core")
Q = c.printed("companion/ch32/expected/l_d_n16.txt", "flow through the channels")
pl = c.reg("pipe_line")
D = float(pl["diameter_cm"])
run = float(pl["run_m"])
rr = float(pl["observer_distance_m"])
# [start: line]
S = math.pi * D * D / 4.0                     # cm2, pipe cross-section
v = Q / S / 100.0                             # m/s, flow speed in the pipe
aL0 = c0 * S * 100.0 / 1e6                    # MBq per metre at the core exit
aL = lambda z: aL0 * math.exp(-lam * z / v)   # MBq/m, decays along the pipe
K_inf = G * aL0 * math.pi / rr                # uniform infinite line, uGy/h


def kerma(z0, zmax):                          # observer opposite the point z0
    f = lambda z: G * aL(z) / (rr * rr + (z - z0) ** 2)
    return quad(f, 0.0, zmax, limit=200)[0]   # uGy/h
# [end: line]
r.kv("pipe diameter (teaching)", D, ".0f", "cm")
r.kv("flow from lesson d", Q, ".4e", "cm3/s")
r.kv("flow speed in the pipe", v, ".3f", "m/s")
r.kv("decay length v/lam", v / lam, ".1f", "m")
r.kv("activity per metre at the core exit", aL0, ".4e", "MBq/m")
r.kv("same, per 1 s of flow", aL0 * v, ".4e", "MBq")
r.line()
rows = [[z, z / v, aL(z), aL(z) / aL0] for z in (0, 5, 10, 20, 40)]
r.table(["z m", "delay s", "MBq/m", "fraction"], rows, [".0f", ".2f", ".3e", ".4f"])
r.line()
r.kv("uniform infinite line, a_L(0), at 1 m", K_inf, ".4e", "uGy/h")
r.kv("same, in Gy/h", K_inf / 1e6, ".4f")
r.line("kerma at 1 m from the axis, pipe run 0 to 40 m, no wall, no water")
rows = [[z0, kerma(z0, run), kerma(z0, run) / K_inf] for z0 in (0.0, 10.0, 20.0, 40.0)]
r.table(["opposite z m", "uGy/h", "/ K_inf"], rows, ["", ".4e", ".4f"])
best = minimize_scalar(lambda z0: -kerma(z0, run), bounds=(0.0, run), method="bounded",
                       options={"xatol": 1e-4})
r.kv("position of the maximum, opposite z", best.x, ".2f", "m")
r.kv("  kerma there", kerma(best.x, run), ".4e", "uGy/h")
r.kv("  / K_inf", kerma(best.x, run) / K_inf, ".4f")
# a point source holding the activity of the 1 m nearest the observer, for contrast
pt = aL(0) * 1.0 * G / (rr * rr)
r.kv("point source with the activity of 1 m of pipe", pt, ".4e", "uGy/h")
r.kv("  its ratio to the line at z = 0", pt / kerma(0.0, run), ".3f")
# half-length rule: the infinite line integral reaches (2/pi) atan(L/r) of its value
r.kv("fraction of an infinite uniform line seen from 20 m", 2 / math.pi * math.atan(20.0 / rr), ".4f")
# the water of the pipe hides part of its own photons: three dimensions, because
# a slanting ray crosses 1/cos(theta) times as much water as a square one
m33 = c.load(33, "model")
E6 = 6.12863
mu6 = float(m33.make_medium("water").mu(E6))
T6 = c.m.uniform_cylinder_escape(mu6, D / 2)
# [start: angle]


def pipe_volume(mu, z0, n=(24, 48, 96)):
    """Kerma rate (uGy/h) at distance rr from the axis, opposite z0, of a pipe
    whose activity fills its cross-section evenly; only photons that cross the
    water without a collision (mu = 0 gives the kerma without water)."""
    R, L = D / 200.0, rr                                    # m
    gx, gw = np.polynomial.legendre.leggauss(n[0])
    rho = R * np.sqrt(0.5 * (gx + 1))                       # equal areas
    psi = (np.arange(n[1]) + 0.5) * 2 * math.pi / n[1]
    tx, tw = np.polynomial.legendre.leggauss(n[2])
    tot = 0.0
    for q, w in zip(rho, 0.5 * gw):
        x, y = q * np.cos(psi), q * np.sin(psi)
        d = np.hypot(L - x, y)                              # distance seen along the pipe
        ux, uy = (L - x) / d, -y / d
        b = x * ux + y * uy
        path = -b + np.sqrt(np.maximum(b * b + R * R - q * q, 0.0))   # water, square ray
        lo, hi = np.arctan((0.0 - z0) / d), np.arctan((run - z0) / d)
        th = 0.5 * (hi - lo)[:, None] * (tx + 1) + lo[:, None]
        f = aL0 * np.exp(-lam * (z0 + d[:, None] * np.tan(th)) / v) \
            * np.exp(-mu * 100.0 * path[:, None] / np.cos(th))
        tot += w * float(np.mean((f * tw).sum(axis=1) * 0.5 * (hi - lo) / d))
    return G * tot
# [end: angle]


K0v, Kuv = pipe_volume(0.0, best.x), pipe_volume(mu6, best.x)
r.kv("mu of water at 6.13 MeV", mu6, ".5f", "1/cm")
r.kv("share uncollided, rays square to the pipe", T6, ".3f")
r.kv("pipe filled evenly over line source, no water", K0v / kerma(best.x, run), ".4f")
r.kv("share uncollided, all rays, at the maximum", Kuv / K0v, ".3f")
r.kv("  same with half the nodes", pipe_volume(mu6, best.x, (12, 24, 48)) / K0v, ".3f")
r.kv("kerma of the uncollided photons, maximum", Kuv, ".3e", "uGy/h")
zs = np.arange(0.0, 40.01, 1.0)
np.savetxt(c.ROOT + "/diagrams/data/ch32-pipe.csv",
           np.column_stack([zs, [kerma(z, run) / 1e6 for z in zs]]),
           delimiter=",", header="z,Gy_h", comments="", fmt="%.6g")
if __name__ == "__main__":
    r.save(c.out("l_d3_pipe"))
