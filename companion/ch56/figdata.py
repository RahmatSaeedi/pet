"""Data of the Chapter 56 figures (diagrams/data/ch56-*.csv), all from the chapter's model functions."""
import math

import numpy as np

import common as c
import l_a_puzzle as pz
import l_pneu as lp
import model as m
from homayoun.report import write_csv

P0, g = c.P0, c.G


def w(name, head, rows):
    write_csv(f"diagrams/data/ch56-{name}.csv", head, rows, ".5g")


# choked flow: 0.5 mm hole, 50 bar upstream, share of the largest flow against the pressure behind the hole
gam = 1.4
rc = m.critical_ratio(gam)
top = c.ORI["Cd"] * math.pi / 4 * .25e-6 * m.choked_flux(50e5, c.T0, c.M_N2 * 1e-3, gam, c.R) / (P0 * c.M_N2 * 1e-3 / (c.R * c.T0)) * 6e4
psi = lambda x: math.sqrt(2 / (gam - 1) * (x ** (2 / gam) - x ** ((gam + 1) / gam)))
w("hole", ["p", "q"], [[50 * x, top * (1 if x <= rc else psi(x) / psi(rc))] for x in np.linspace(0.02, 1, 197)])
tau = m.tank_tau(0.05, math.pi / 4 * 1e-6, 0.8, 1.4, c.M_N2 * 1e-3, c.T0, c.R)
w("bottle", ["t", "p", "s"], [[t, 200 * math.exp(-t * 60 / tau), max(0, 200 * (1 - t * 60 / tau))] for t in np.linspace(0, 20, 101)])
w("shot", ["L", "t"], [[L, lp.t_for_L(L)] for L in np.linspace(5, 130, 51)])
w("motion", ["x", "v"], [[x, lp.v_ss * math.sqrt(1 - math.exp(-2 * lp.k * x / lp.M_eff))] for x in np.linspace(0, 15, 151)])
PUR = c.PUR
V, C0 = PUR["V_system_L"], PUR["O2_start"]
w("purge", ["g", "c"], [[x, C0 * math.exp(-x / V)] for x in np.linspace(0, 8.4, 43)])
r5 = 5e5 / P0
w("purgec", ["g", "c"], [[k * V * (r5 - 1), C0 * r5 ** -k] for k in range(0, 8)])
w("purgev", ["g", "c"], [[k * V * 0.9, C0 * 10.0 ** -k] for k in range(0, 6)])
Rm, y0 = c.ROOM, C0
Qv = Rm["V_m3"] * Rm["ach_per_h"] / 3600
Qg = c.hv(56, "gas.hole_release_m3_s")
A = math.pi / 4 * 9e-6
t0 = m.tank_tau(0.05, A, 0.8, 1.4, c.M_N2 * 1e-3, c.T0, c.R)
Q0 = m.hole_free_flow(200e5, 3.0, 0.8, c.T0, c.M_N2 * 1e-3, 1.4, c.R, P0)
rows, y, t, dt = [], y0, 0.0, 0.5
while t <= 3600:
    if abs(t % 30) < 1e-9:
        rows.append([t / 60, 100 * m.room_o2_time(y0, Qv, Qg, Rm["V_m3"], t), 100 * y])
    f = lambda yy, tt: (Qv * y0 - (Qv + Q0 * math.exp(-tt / t0)) * yy) / Rm["V_m3"]
    k1 = f(y, t); k2 = f(y + dt / 2 * k1, t + dt / 2)
    y += dt * k2
    t += dt
w("room", ["t", "a", "b"], rows)
d = c.ROPE["stretch_mm"] * 1e-3
om = math.sqrt(g / d)
v = 2 / 60
vs = math.sqrt(2 * g * c.ROPE["slack_m"])
w("rope", ["t", "a", "b"], [[1e3 * t, 1 + v / math.sqrt(g * d) * math.sin(om * t), max(0, 1 - math.cos(om * t) + vs / math.sqrt(g * d) * math.sin(om * t))] for t in np.linspace(0, .1, 101)])
import l_crane as lc  # noqa: E402
rows = []
for z in np.linspace(0, 8.5, 86):
    rows.append([z] + [m.speed_in_water(math.sqrt(2 * g * h), lc.k_f, lc.vt_f, z) for h in (1.0, 5.0)] + [math.sqrt(2 * g * (5 + z))])
w("water", ["z", "a", "b", "n"], rows)
w("ppm", ["q", "p"], [[q, c.LAB["leak_mL_min"] * y0 / q * 1e6] for q in np.geomspace(20, 3000, 41)])
F = c.FLM
w("flam", ["t", "x"], [[h, 100 * (1 - math.exp(-F["release_L_min"] * h * 60 / (F["room_m3"] * 1e3)))] for h in np.linspace(0, 16, 33)])
B, W = pz.BASE, c.WKD


def curve(z, **k):
    x = pz.ring(z, **k)
    tc = z["V"] * x["p1"] / (P0 * x["q"] / 6e4) / 3600
    return lambda h: (x["p1"] * math.exp(-h / tc) - P0) / 1e5


cs = [curve(B), curve(B, hole=False), curve(B, drain=False), curve(dict(B, V=B["V"] + 1))]
w("answer", ["h"] + list("abcd"), [[h] + [f(h) for f in cs] for h in np.linspace(0, 61, 62)])
print("figure data written")
