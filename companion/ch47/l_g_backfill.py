"""Lesson g-night, second question: how permeable must the backfill be? The bucket model of
l_g_night lets the water of the ring stand level at once down to the base of the tank.
Here the flow is solved in r and z (axisymmetric, the box replaced by a cylinder of the same
plan area), with a free water surface in every column, a tight tank, and a ring of backfill
with its own permeability. Same yard, same rain, 8 hours. Heads: height above the clay (m).

Cells: height DZ; columns: 12 under the tank, 6 in the ring, 34 outside, growing outward.
In every step the heads of the saturated cells come from one sparse linear system (implicit
in time); the free surface of a column stores AIR cubic metres per cubic metre. When the
mean pressure on the base carries the weight, the tank floats: a thin gap opens, the water
in it has ONE head, and the tank rises with it."""
import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl

import common as c
import model as m
from homayoun.report import Report

L, F, RF, G, N = c.R("soil_layers"), c.R("footing"), c.R("rainfall"), c.R("groundwater"), c.R("night")
V = c.V()
ox, oy = F["tank_x_m"] + 2 * F["wall_t_m"], F["tank_y_m"] + 2 * F["wall_t_m"]
A = ox * oy
HW = V["W_tank"] / (m.GW * A)                    # column of water that carries the tank, m
BASE, CLAY = 5.3, G["aquifer_base_m"]
ZB = CLAY - BASE                                 # base of the tank above the clay
AIR_G, AIR_F = N["air_gravel"], V["air"]
KS = G["k_sand_m_s"]
RAIN = V["night_i"] / 1000 / 3600                # m/s
SOAK = 1 - RF["runoff_C"][2]
QYARD = RF["runoff_C"][1] * RAIN * N["yard_m2"]


def run(ratio, dz=0.1, dt=60.0, hours=8.0):
    w = N["ring_m"]
    Ap = (ox + 2 * w) * (oy + 2 * w)
    rt, re = math.sqrt(A / math.pi), math.sqrt(Ap / math.pi)
    rf = list(np.linspace(0, rt, 13)) + list(np.linspace(rt, re, 7)[1:])
    dr = 0.2
    while rf[-1] < 80:
        rf.append(rf[-1] + dr)
        dr *= 1.14
    rf = np.array(rf)
    rc, ar = 0.5 * (rf[1:] + rf[:-1]), math.pi * (rf[1:] ** 2 - rf[:-1] ** 2)
    nr, nz, nt = len(rc), int(round(CLAY / dz)), 12
    kb = int(round(ZB / dz))                     # first layer above the base
    K = np.full((nr, nz), KS)
    K[12:18, kb:] = KS * ratio
    air = np.full(nr, AIR_F)
    air[12:18] = AIR_G
    eta = np.full(nr, CLAY - L["z_water_m"])
    kw0 = None
    H = np.full((nr, nz), CLAY - L["z_water_m"])
    Hg, afloat, rise, tc = None, False, 0.0, float("nan")
    ring = slice(12, 18)
    spilled = 0.0
    for s in range(int(round(hours * 3600 / dt))):
        top = np.minimum((eta / dz - 1e-9).astype(int), nz - 1)
        top[:nt] = kb - 1
        idx = -np.ones((nr, nz), int)
        n = 0
        for i in range(nr):
            idx[i, :top[i] + 1] = np.arange(n, n + top[i] + 1)
            n += top[i] + 1
        ig = n
        size = n + (1 if afloat else 0)
        R, C, D, b = [], [], [], np.zeros(size)
        diag = np.zeros(size)

        def link(p, q, g):
            R.extend([p, q]); C.extend([q, p]); D.extend([-g, -g])
            diag[p] += g; diag[q] += g
        thick = np.full((nr, nz), dz)
        for i in range(nt, nr):
            thick[i, top[i]] = max(eta[i] - top[i] * dz, 0.02 * dz)
        for i in range(nr):
            for k in range(top[i]):              # vertical
                a, d = K[i, k], K[i, k + 1]
                link(idx[i, k], idx[i, k + 1], ar[i] / (0.5 * dz / a + 0.5 * dz / d))
            if i + 1 < nr:                       # radial; the tank wall is tight above the base
                for k in range(min(top[i], top[i + 1]) + 1):
                    t = 0.5 * (thick[i, k] + thick[i + 1, k])
                    g = 2 * math.pi * t / (math.log(rf[i + 1] / max(rc[i], 1e-9)) / K[i, k] + math.log(rc[i + 1] / rf[i + 1]) / K[i + 1, k])
                    link(idx[i, k], idx[i + 1, k], g)
        for i in range(nt, nr):                  # free surface
            p = idx[i, top[i]]
            st = air[i] * ar[i] / dt
            diag[p] += st
            b[p] += st * eta[i] + SOAK * RAIN * ar[i]
        qr = QYARD + SOAK * RAIN * A             # yard, and the rain on the roof of the tank
        for i in range(12, 18):
            b[idx[i, top[i]]] += qr * ar[i] / ar[ring].sum()
        if afloat:
            diag[ig] += A / dt
            b[ig] += A / dt * Hg
            for i in range(nt):
                link(ig, idx[i, kb - 1], K[i, kb - 1] * ar[i] / (dz / 2))
            link(ig, idx[12, kb], 2 * math.pi * rt * dz * K[12, kb] / (0.5 * (rf[13] - rf[12])))
        M = sp.csr_matrix((D + list(diag), (R + list(range(size)), C + list(range(size)))), shape=(size, size))
        x = sl.spsolve(M.tocsc(), b)
        eta[nt:] = [x[idx[i, top[i]]] for i in range(nt, nr)]
        over = np.maximum(eta - CLAY, 0)
        spilled += float((over * ar * air)[nt:].sum())
        eta = np.minimum(eta, CLAY)
        if afloat:
            Hg = float(x[ig])
            rise = max(rise, Hg - ZB - HW)
            col = Hg - ZB
        else:
            col = float(sum(x[idx[i, kb - 1]] * ar[i] for i in range(nt)) / A) - ZB
            if col >= HW:
                afloat, Hg, tc = True, ZB + col, (s + 1) * dt / 3600
    ring_lv = CLAY - float((eta[ring] * ar[ring]).sum() / ar[ring].sum())
    return ring_lv, BASE - (col - rise), rise, tc, spilled


if __name__ == "__main__":
    r = Report()
    r.line("night of the puzzle in r and z; k ratio: backfill over sand")
    r.line("cells 0.10 m high, 0.19 m wide in the ring; step 60 s; 8 h of rain")
    r.line("base level: pressure under the tank as the depth of a still water table")
    r.line("  ratio  ring level m  base level m   rise m  afloat at h  spilled m3")
    pub = {}
    for ratio in (1, 2, 5, 10, 30, 100):
        a = run(ratio)
        pub["bf_rise_%d" % ratio], pub["bf_ring_%d" % ratio], pub["bf_press_%d" % ratio] = a[2], a[0], a[1]
        r.line(f"  {ratio:5d}  {a[0]:9.3f}  {a[1]:12.3f}   {a[2]:9.3f}  {a[3]:9.2f}  {a[4]:9.1f}")
    r.line("half the cell height (0.05 m) and half the time step")
    for ratio in (10, 100):
        a = run(ratio, 0.05, 30.0)
        pub["bf_rise_%d_fine" % ratio] = a[2]
        r.line(f"  {ratio:5d}  {a[0]:9.3f}  {a[1]:12.3f}   {a[2]:9.3f}  {a[3]:9.2f}  {a[4]:9.1f}")
    r.save(c.out("l_g_backfill"))
    c.publish(**pub)
