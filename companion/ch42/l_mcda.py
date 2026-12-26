"""Lesson h-mcda: choosing a site cell on a fictional 10 x 10 grid (5 km cells) by weighted criteria.

Five criteria layers (seismic PGA proxy, flood margin, population, distance to the river (cooling water), access),
two exclusion rules, min-max scoring, and the tests a ranking must pass: weight sensitivity,
normalisation sensitivity and rank reversal when an alternative is added (A-829, all invented)."""
from __future__ import annotations

import math

import numpy as np

import common as c

Report = c.Report
K = c.MC
NAMES = ["seismic", "flood", "population", "water", "access"]
BENEFIT = np.array([False, True, False, False, False])   # True: larger is better


def layers():
    rng = np.random.default_rng(K["seed"])
    nx, ny = K["nx"], K["ny"]
    X, Y = np.meshgrid(np.arange(nx) * 5.0 + 2.5, np.arange(ny) * 5.0 + 2.5, indexing="ij")
    pga = 0.55 * np.exp(-np.abs(Y - 0.5 * 5.0 * ny + 0.3 * (X - 25)) / 20.0) + 0.08 + 0.02 * rng.standard_normal((nx, ny))
    flood = 1.0 + 0.12 * np.abs(X - 10.0) + 0.6 * rng.standard_normal((nx, ny))
    pop = 4000 * np.exp(-((X - 35) ** 2 + (Y - 15) ** 2) / 300.0) + 1500 * np.exp(-((X - 10) ** 2 + (Y - 40) ** 2) / 200.0) + 100 * rng.random((nx, ny))
    air = np.abs(X - 10.0) + 2.0 * rng.random((nx, ny))
    acc = np.minimum(np.abs(X - 30.0), np.abs(Y - 25.0)) + 1.0
    return np.stack([pga, flood, pop, air, acc], axis=-1).reshape(-1, 5), X.ravel(), Y.ravel()


def score(F, w, mode="minmax"):
    A = F.copy()
    if mode == "minmax":
        lo, hi = A.min(0), A.max(0)
        Z = (A - lo) / (hi - lo)
    elif mode == "vector":
        Z = A / np.sqrt((A ** 2).sum(0))
        lo, hi = Z.min(0), Z.max(0)
        Z = (Z - lo) / (hi - lo)
    else:  # ratio to the best value
        Z = np.where(BENEFIT, A / A.max(0), A.min(0) / A)
        return Z @ w
    Z = np.where(BENEFIT, Z, 1 - Z)
    return Z @ w


def main():
    r = Report()
    F, X, Y = layers()
    w0 = np.array([K["w_seis"], K["w_flood"], K["w_pop"], K["w_water"], K["w_access"]])
    r.line(f"grid {K['nx']} x {K['ny']} cells of 5 km = {F.shape[0]} candidates; weights {w0.tolist()} (sum {w0.sum():.2f})")
    ok = (F[:, 0] <= K["excl_pga_g"]) & (F[:, 1] >= K["excl_flood_m"])
    r.line(f"exclusion: PGA proxy <= {K['excl_pga_g']} g and flood margin >= {K['excl_flood_m']} m keeps {int(ok.sum())} of {len(ok)} cells")
    Fk = F[ok]
    idx = np.where(ok)[0]
    s = score(Fk, w0)
    order = np.argsort(-s)
    r.line()
    r.line("top five cells (min-max scoring, base weights)")
    rows = [[f"({X[idx[i]]:.1f},{Y[idx[i]]:.1f})", s[i]] + list(Fk[i]) for i in order[:5]]
    r.table(["cell [km]", "score", "PGA", "flood m", "pop", "river km", "access km"], rows, ["s", ".4f", ".3f", ".2f", ".0f", ".1f", ".1f"])
    best = order[0]
    r.line()
    rng = np.random.default_rng(K["seed"] + 1)
    N = 20000
    wins = np.zeros(len(Fk))
    for _ in range(N):
        w = rng.dirichlet(50.0 * w0)
        wins[np.argmax(score(Fk, w))] += 1
    wins /= N
    top = np.argsort(-wins)[:4]
    r.line(f"weights drawn from a Dirichlet distribution centred on the base weights (concentration 50), N = {N}")
    r.table(["cell [km]", "P(best)", "se"], [[f"({X[idx[i]]:.1f},{Y[idx[i]]:.1f})", wins[i], math.sqrt(wins[i] * (1 - wins[i]) / N)] for i in top], ["s", ".4f", ".4f"])
    r.line(f"wins of the other base top-five cells: rank 3 {X[idx[order[2]]]:.1f},{Y[idx[order[2]]]:.1f} -> {int(round(wins[order[2]] * N))} of {N}; "
           f"rank 4 {X[idx[order[3]]]:.1f},{Y[idx[order[3]]]:.1f} -> {int(round(wins[order[3]] * N))} of {N}; "
           f"all cells outside the four listed: {int(round((1 - wins[top].sum()) * N))} of {N}")
    r.line()
    r.line("the best cell under three normalisations")
    rows = []
    for mode in ("minmax", "vector", "ratio"):
        ss = score(Fk, w0, mode)
        o = np.argsort(-ss)
        rows.append([mode, f"({X[idx[o[0]]]:.1f},{Y[idx[o[0]]]:.1f})", ss[o[0]], f"({X[idx[o[1]]]:.1f},{Y[idx[o[1]]]:.1f})"])
    r.table(["scheme", "best", "score", "second"], rows, ["s", "s", ".4f", "s"])
    r.line()
    # rank reversal: add one dominated-by-all alternative far outside the range of one criterion
    r.line("rank reversal: add one extra poor alternative (huge population) and recompute")
    Fz = np.vstack([Fk, [0.4, 2.5, 4 * F[:, 2].max(), 60.0, 20.0]])
    s2 = score(Fz, w0)[:-1]
    o2 = np.argsort(-s2)
    top5 = order[:5]
    flips = sum(1 for a in range(5) for b in range(a + 1, 5) if (s[top5[a]] - s[top5[b]]) * (s2[top5[a]] - s2[top5[b]]) < 0)
    r.line(f"  best cell unchanged: {o2[0] == best}; order flips among the base top five: {flips} of 10 pairs")
    c.publish(mcda_kept=int(ok.sum()), mcda_best=[float(X[idx[best]]), float(Y[idx[best]])], mcda_pbest=float(wins.max()),
              mcda_flips=flips, mcda_N=N, mcda_best_same=bool(o2[0] == best), mcda_scores=[float(v) for v in s[order[:5]]])
    r.save(c.out("l_mcda"))


if __name__ == "__main__":
    main()
