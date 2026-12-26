r"""The opening puzzle with scattered photons, averaged over the body: hole_mc.py with many detectors.

Four geometries: as drawn, hole closed, wall twice as thick, hole (and the person in front of it) facing the source.
Detectors on a grid over the width (5 places, 40 cm) and half the height (3 places, 0 to 30 cm above the plane of the source)
of three bodies: front, desk, and the desk moved 0.5 m either way along the wall.  Scattered photons: next-event estimator
of hole_mc.run, then Simpson's rule.  Direct photons: exact lead path on a fine grid.  mu without coherent scattering.
Slow (minutes); result in expected/body_mc.json."""
import json
import math
import os
import sys

import numpy as np

import hole_mc as H
import puzzle as p
from homayoun.report import ROOT

Q = p.P0
B, HT = 100 * Q["b"], 30.0
FX, FY = np.array([-1, -0.5, 0, 0.5, 1.0]) * B, np.array([0.0, HT / 2, HT])
SX, SY = np.array([1, 4, 2, 4, 1]) / 12, np.array([1, 4, 1]) / 6


def direct(x0, z, hole, ys):
    xs = x0 + B * (2 * (np.arange(400) + 0.5) / 400 - 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    P = np.stack([X.ravel(), Y.ravel(), np.full(X.size, z)], 1)
    r2 = np.sum(P * P, 1)
    D = P / np.sqrt(r2)[:, None]
    L = H.lead_len(D * (H.S / D[:, 2])[:, None], D, hole)
    k = sum(w * np.exp(-float(H.lead.mu(E, "total")) * L) for E, w in H.LINES) / r2 * H.KI
    return float(k.mean())


def one(n, w_cm, o_cm, hole, seed):
    H.W, H.O = w_cm, o_cm
    who = {"front": (o_cm, 100 * Q["zf"])}
    for lab, dx in (("desk", 0), ("desk+50", 50), ("desk-50", -50)):
        who[lab] = (100 * Q["xd"] + dx, 100 * Q["zd"])
    H.DET = {(k, i, j): np.array([x + FX[i], FY[j], z]) for k, (x, z) in who.items() for i in range(5) for j in range(3)
             if len(k) < 5 or k == "front" or j == 0}
    sc = H.run(n, hole, seed)
    out = {}
    for k, (x, z) in who.items():
        wid = sum(SX[i] * sc[k, i, 0][0] for i in range(5))
        se = math.sqrt(sum((SX[i] * sc[k, i, 0][1]) ** 2 for i in range(5)))
        o = dict(direct=direct(x, z, hole, np.array([0.0])), scattered=wid, se=se)
        if (k, 0, 1) in sc:
            ys = HT * (np.arange(150) + 0.5) / 150
            o["trunk_direct"] = direct(x, z, hole, ys)
            o["trunk_scattered"] = sum(SX[i] * SY[j] * sc[k, i, j][0] for i in range(5) for j in range(3))
        out[k] = o
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    W, O = 100 * Q["w"], 100 * Q["o"]
    res = {"n_per_line": n}
    for lab, w, o, h in (("drawn", W, O, True), ("closed", W, O, False), ("double", 2 * W, O, True), ("facing", W, 0.0, True)):
        res[lab] = one(n, w, o, h, 571)
        print(lab, json.dumps(res[lab]), flush=True)
    with open(os.path.join(ROOT, "companion", "ch57", "expected", "body_mc.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
