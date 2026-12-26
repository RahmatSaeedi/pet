"""Lesson g-night, last question: what survives when ALL inputs of the night model are
uncertain at once? The bucket model of l_g_night, many nights in one array: eight inputs
(yard, permeability of the sand, air of the made ground, pore space of the gravel, width of
the ring, soil on the roof, rain of the night, share that soaks) are drawn independently
and evenly between (1 - x) and (1 + x) times the value of the puzzle. Fixed seed."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

L, F, RF, G, N = c.R("soil_layers"), c.R("footing"), c.R("rainfall"), c.R("groundwater"), c.R("night")
V = c.V()
ox, oy = F["tank_x_m"] + 2 * F["wall_t_m"], F["tank_y_m"] + 2 * F["wall_t_m"]
A, HB = ox * oy, F["tank_inner_depth_m"] + 2 * F["slab_t_m"]
GM, GS = m.layer_gamma(L, 0, False), m.layer_gamma(L, 0, True)
NC, SEED = 1500, 4724


def rises(f, yard_on=1.0, soak_on=1.0, dr=0.5, rmax=60.0):
    """Rise of the tank (m) for every row of factors f (cases x 8)."""
    n = len(f)
    yard, k = N["yard_m2"] * f[:, 0] * yard_on, G["k_sand_m_s"] * f[:, 1]
    air, airg, w, cov = V["air"] * f[:, 2], N["air_gravel"] * f[:, 3], N["ring_m"] * f[:, 4], F["tank_cover_m"] * f[:, 5]
    rain, soak = V["night_i"] / 3.6e6 * f[:, 6], np.minimum((1 - RF["runoff_C"][2]) * f[:, 7], 1.0) * soak_on
    zb = cov + HB
    base, h0 = G["aquifer_base_m"], G["aquifer_base_m"] - L["z_water_m"]
    # balance depth: moist cover above the water, saturated below it
    z1 = zb - (V["W_conc"] / A + GM * cov) / m.GW
    z2 = (m.GW * zb - V["W_conc"] / A - GS * cov) / (GM - GS + m.GW)
    hc = base - np.where(z1 >= cov, z1, z2)
    Ap = (ox + 2 * w) * (oy + 2 * w)
    Ag, re = Ap - A, np.sqrt(Ap / math.pi)
    nr = int(round((rmax - 6.0) / dr))
    rf = re[:, None] + np.arange(nr + 1) * dr
    vol = math.pi * (rf[:, 1:] ** 2 - rf[:, :-1] ** 2)
    h, hp, rise = np.full((n, nr), h0), np.full(n, h0), np.zeros(n)
    dt = 0.2 * air.min() * dr * dr / (k.max() * base)
    qy = RF["runoff_C"][1] * rain * yard
    for _ in range(int(N["duration_h"] * 3600 / dt)):
        q = np.zeros((n, nr + 1))
        q[:, 0] = k * 0.5 * (hp + h[:, 0]) * (hp - h[:, 0]) / (dr / 2) * 2 * math.pi * re
        q[:, 1:-1] = k[:, None] * 0.5 * (h[:, :-1] + h[:, 1:]) * (h[:, :-1] - h[:, 1:]) / dr * 2 * math.pi * rf[:, 1:-1]
        store = Ag * airg + np.where(hp >= hc, A, 0.0)
        hp = np.minimum(hp + dt * (qy + rain * soak * Ap - q[:, 0]) / store, base)
        h = h + dt * ((q[:, :-1] - q[:, 1:]) / vol + (rain * soak)[:, None]) / air[:, None]
        rise = np.maximum(rise, hp - hc)
    return rise


r = Report()
r.kv("the puzzle itself (coarse cells)", rises(np.ones((1, 8)))[0], ".3f", "m")
r.line("%d random nights in each row, seed %d" % (NC, SEED))
r.line("  range   rises %   5 % to 95 % cm   10-30 cm %   rain only %   yard only %")
rng = np.random.default_rng(SEED)
pub = {}
for x in (0.10, 0.25, 0.50):
    f = 1 + x * (2 * rng.random((NC, 8)) - 1)
    z, zr, zy = rises(f), rises(f, yard_on=0.0), rises(f, soak_on=0.0)
    lo, hi = np.quantile(z, [0.05, 0.95])
    s = [100 * float((z > 0).mean()), 100 * lo, 100 * hi, 100 * float(((z >= 0.10) & (z <= 0.30)).mean()), 100 * float((zr > 0).mean()), 100 * float((zy > 0).mean())]
    for nm, v in zip(("up", "lo", "hi", "near", "rain", "yard"), s):
        pub["rnd%02d_%s" % (round(100 * x), nm)] = v
    r.line(f"  {100 * x:4.0f} %  {s[0]:6.0f}    {s[1]:5.0f} to {s[2]:4.0f}     {s[3]:8.0f}     {s[4]:8.1f}     {s[5]:8.0f}")
r.save(c.out("l_g_random"))
c.publish(**pub)
