r"""Scattered photons in the opening puzzle: the same wall and hole as puzzle.py, by Monte Carlo.

Point source, lead slab with a round hole, two point detectors (front, desk).  Free flight by delta tracking,
Klein-Nishina scattering on free electrons, photoelectric absorption as a weight, and at every collision the
expected share is sent to each detector along the exact lead path (next-event estimator).  No coherent
scattering, fluorescence, air or room scattering; so mu here is the no-coherent one.  All I-131 lines above
0.28 MeV with a share over 0.3 per cent.  Slow (minutes); result in expected/hole_mc.json."""
import json
import math
import os
import sys

import numpy as np

import common as c
import puzzle as p
from homayoun.report import ROOT

M = c.M33
lead = c.MED["lead"]
Q = p.P0
S, W, A, O = 100 * Q["s"], 100 * Q["w"], 100 * Q["a"], 100 * Q["o"]
DET = {"front": np.array([100 * Q["o"], 0.0, 100 * Q["zf"]]), "desk": np.array([100 * Q["xd"], 0.0, 100 * Q["zd"]])}
KI = c.BATCH_GBQ["I-131"] * 1000 * c.GK("I-131") * 1e4          # uGy/h cm2
LINES = [(E, w) for E, w in p.kept if w > 0.003]


def lead_len(P, D, hole):
    """Lead (cm) from points P in the slab along unit vectors D to z = +inf."""
    s1 = np.where(D[:, 2] > 1e-9, (S + W - P[:, 2]) / np.maximum(D[:, 2], 1e-9), np.inf)
    s0 = np.maximum(0.0, (S - P[:, 2]) / np.maximum(D[:, 2], 1e-9))
    tot = s1 - s0
    if not hole:
        return tot
    a = D[:, 0] ** 2 + D[:, 1] ** 2
    dx = P[:, 0] - O
    b = dx * D[:, 0] + P[:, 1] * D[:, 1]
    cc = dx ** 2 + P[:, 1] ** 2 - A * A
    disc = b * b - a * cc
    ok = (disc > 0) & (a > 1e-12)
    sq = np.sqrt(np.maximum(disc, 0))
    aa = np.maximum(a, 1e-12)
    lo = np.maximum(np.where(ok, (-b - sq) / aa, 0.0), s0)
    hi = np.minimum(np.where(ok, (-b + sq) / aa, 0.0), s1)
    return tot - np.maximum(0.0, hi - lo)


def run(n, hole, seed, batches=20):
    """{detector: (scattered kerma uGy/h, standard error)}; sum over lines."""
    rng = np.random.default_rng(seed)
    out = {k: np.zeros(batches) for k in DET}
    cmin = math.cos(math.atan(2.0))                                 # source cone: rays up to 63 degrees
    for E0, w0 in LINES:
        for ib in range(batches):
            m = n // batches
            cz = rng.uniform(cmin, 1, m)
            ph = rng.uniform(0, 2 * math.pi, m)
            sz = np.sqrt(1 - cz * cz)
            D = np.stack([sz * np.cos(ph), sz * np.sin(ph), cz], 1)
            P = D * (S / cz)[:, None]
            wt = np.full(m, (1 - cmin) / 2)
            E = np.full(m, E0)
            while E.size:
                mt = lead.mu(E, "total")
                P = P + D * (rng.exponential(1.0, E.size) / mt)[:, None]
                keep = (P[:, 2] > S) & (P[:, 2] < S + W)
                P, D, E, wt, mt = P[keep], D[keep], E[keep], wt[keep], mt[keep]
                if not E.size:
                    break
                solid = ((P[:, 0] - O) ** 2 + P[:, 1] ** 2 > A * A) if hole else np.ones(E.size, bool)
                Ps, Ds, Es, ws = P[solid], D[solid], E[solid], wt[solid] * (lead.mu(E[solid], "incoh") / mt[solid])
                for k, X in DET.items():
                    v = X - Ps
                    r = np.linalg.norm(v, axis=1)
                    u = v / r[:, None]
                    ct = np.sum(u * Ds, 1)
                    E2 = Es / (1 + Es / M.ME_C2 * (1 - ct))
                    L = lead_len(Ps, u, hole)
                    f = ws * M.kn_pdf_solid_angle(Es, ct) * np.exp(-lead.mu(np.maximum(E2, 0.1), "total") * L) / r ** 2
                    f = f * (E2 > 0.1) * M.air_kerma_response(np.maximum(E2, 0.02))
                    out[k][ib] += w0 * KI * f.sum() / m * 4 * math.pi / float(M.air_kerma_response(E0))
                ct = M.kn_sample_cos(Es, rng)
                D[solid] = M._rotate(Ds, ct, rng)
                E[solid] = Es / (1 + Es / M.ME_C2 * (1 - ct))
                wt[solid] = ws
                live = (E > 0.1) & (wt > 1e-6)
                P, D, E, wt = P[live], D[live], E[live], wt[live]
    return {k: (float(v.mean()), float(v.std(ddof=1) / math.sqrt(batches))) for k, v in out.items()}


def direct(hole):
    r = {}
    for k, X in DET.items():
        L = 100 * p.lead_path(Q, X[0], X[2], hole)
        r[k] = KI * sum(w * math.exp(-float(lead.mu(E, "total")) * L) for E, w in LINES) / float(X @ X)
    return r


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
    res = {"n_per_line": n}
    for lab, h in (("hole", True), ("wall", False)):
        sc, di = run(n, h, 570), direct(h)
        res[lab] = {k: {"direct": di[k], "scattered": sc[k][0], "se": sc[k][1]} for k in DET}
        print(lab, res[lab], flush=True)
    with open(os.path.join(ROOT, "companion", "ch57", "expected", "hole_mc.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
