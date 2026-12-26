"""Shared pieces of the two-box puzzle: quarter-g ground, roof motion, bolts, boxes."""
import math

import numpy as np

import common as c
import model as m

G = c.G
P = c.R("puzzle")
SK, AN = c.R("skid"), c.R("anchors")
A0 = c.hv(42, "seismic.pga_475_a")          # Chapter 42, tag m, in g
W = SK["mass_kg"] * G / 1e3                  # kN
ZS = c.R("damping")["zeta_struct"]
F, Z = P["f_box_Hz"], P["zeta_box"]


def ground(seed=None):
    t, a, dt = c.motion(A0, seed)
    return t, a, dt


def floors(acc, dt, scale=1.0):
    """Absolute accelerations of the three floors (exact modal superposition)."""
    M, K = c.bldg3()
    w, ph = m.modes(M, K * scale ** 2)
    gam, _ = m.participation(M, ph)
    return sum(np.outer(gam[i] * ph[:, i], m.abs_acc(acc, dt, w[i], ZS)) for i in range(3))


def peak(acc, dt, f=F, z=Z):
    """Peak absolute acceleration (g) of a box of frequency f on a support moving with acc."""
    return float(np.max(np.abs(m.abs_acc(acc, dt, 2 * math.pi * f, z)))) / G


def pga(acc):
    return float(np.max(np.abs(acc))) / G


def bolts(a, h=None):
    """(tension per far anchor, shear per anchor, linear sum, ellipse sum); no vertical motion."""
    q = m.anchor_loads(W, a, 0.0, SK["h_cg_m"] if h is None else h, SK["width_m"], SK["depth_m"], SK["anchor_x_m"], SK["anchor_y_m"])
    T, V = q["T"], q["V"]
    return T, V, m.interaction_linear(T, AN["T_n_kN"], V, AN["V_n_kN"]), m.interaction_ellipse(T, AN["T_n_kN"], V, AN["V_n_kN"])


def coupled(acc, dt, f=F, z=Z):
    """Box as a fourth mass on the roof: it pushes back on the building. Peak box acceleration (g)."""
    from scipy.linalg import expm
    M, K = c.bldg3()
    w, ph = m.modes(M, K)
    Mp = M @ ph
    C = Mp @ np.diag(2 * ZS * w) @ Mp.T
    mb = SK["mass_kg"]
    kb, cb = mb * (2 * math.pi * f) ** 2, 2 * z * mb * 2 * math.pi * f
    M4, K4, C4 = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4))
    M4[:3, :3], K4[:3, :3], C4[:3, :3] = M, K, C
    M4[3, 3] = mb
    for X, x in ((K4, kb), (C4, cb)):
        X[2, 2] += x
        X[3, 3] += x
        X[2, 3] -= x
        X[3, 2] -= x
    Mi = np.linalg.inv(M4)
    A = np.zeros((10, 10))                   # state u, v, support acceleration and its slope
    A[:4, 4:8] = np.eye(4)
    A[4:8, :4], A[4:8, 4:8], A[4:8, 8] = -Mi @ K4, -Mi @ C4, -1.0
    A[8, 9] = 1.0
    E = expm(A * dt)
    x, best = np.zeros(8), 0.0
    for i in range(len(acc) - 1):
        s = np.concatenate([x, [acc[i], (acc[i + 1] - acc[i]) / dt]])
        x = (E @ s)[:8]
        best = max(best, abs(Mi[3] @ (K4 @ x[:4] + C4 @ x[4:])))
    return best / G
