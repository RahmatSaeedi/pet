"""WE 37-3 (A): draining a generic pool through a breach (Torricelli),
and why penetration elevation is a design question. Hand route: the closed
form; numerical route: an RK4 integration of the level ODE."""
import math

import numpy as np

import common as c
from homayoun import data
from homayoun.report import Report

m = c.own
pp = data.reg("ch22.pool")
br = data.reg("ch37.breach")
A, H = float(pp["surface_m2"]), float(pp["depth_m"])
a = math.pi / 4 * float(br["diameter_m"]) ** 2
Cd = float(br["Cd"])
zt = float(br["core_top_m"])
r = Report()
r.line("WE 37-3: draining a generic pool (Torricelli, no siphon)")
r.kv("A, H, a", f"{A:.1f} m2, {H:.1f} m, {a*1e4:.2f} cm2")
t_cf = m.drain_time(A, a, H, zt, Cd)
r.kv("hand: time for the level to reach the core top", t_cf / 3600, ".3f", "h")


def rk4(z, t_end, dt=1.0):
    h = H - z
    t = 0.0
    f = lambda hh: -Cd * a * math.sqrt(2 * m.G * max(hh, 0.0)) / A  # noqa: E731
    out = [(0.0, h)]
    while t < t_end:
        k1 = f(h); k2 = f(h + dt * k1 / 2); k3 = f(h + dt * k2 / 2)
        k4 = f(h + dt * k3)
        h += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        t += dt
        out.append((t, max(h, 0.0)))
    return np.array(out)


tr = rk4(0.0, 3 * 3600.0)
j = int(np.argmax(tr[:, 1] + 0.0 <= zt)) if np.any(tr[:, 1] <= zt) else -1
r.kv("RK4 (dt = 1 s): level reaches the core top at", tr[j, 0] / 3600, ".3f", "h")
r.kv("difference RK4 - hand", (tr[j, 0] - t_cf), ".2f", "s")
r.line()
r.line("Elevation of the opening against what stays covered")
rows = []
for z in br["elevations_m"]:
    zb = float(br["core_bottom_m"])
    out = ("covered by %.1f m" % (z - zt) if z >= zt else
           ("bottom %.1f m covered" % (z - zb) if z > zb else "bare"))
    rows.append([z, H - z, m.drain_flow(a, H - z, Cd) * 1e3, out])
r.table(["z m", "head m", "start flow L/s", "outcome"], rows,
        [".1f", ".1f", ".1f", ""])
r.line()
r.line("The hand time to the top falls as the opening rises, until it is")
r.line("above the core top, where the level never reaches the core.")
r.kv("hand time if the opening is at 1.0 m", m.drain_time(A, a, H - 1.0, zt - 1.0, Cd) / 3600, ".3f", "h")
r.kv("flow when the level has dropped to 1.6 m (z = 0)", m.drain_flow(a, 1.6, Cd) * 1e3, ".1f", "L/s")
r.save(c.out("we3_drain"))
