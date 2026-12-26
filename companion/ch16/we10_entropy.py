"""WE 16-10 (N): Shannon entropy of the fission source and the number of
inactive generations, on the 1-D core row (A-302, A-313).

Two runs with the same data: the first fission source uniform over the fuel,
and a deliberately poor start with every site in the inner 10 % of the fuel.
The dominance ratio of the row (Chapter 10 solver) predicts how fast the
first-guess error dies away.
"""
from __future__ import annotations

import math

import numpy as np

from common import core_regions, core_spec, load, model, reg
from homayoun.report import Report, write_csv
from we5_trap import row_geom


def dominance():
    """k2/k1 of the row from the decay of the power-iteration error."""
    s = core_spec()
    m10 = load(10, "model")
    sol = m10.fd_solve([(m, w) for m, w in core_regions()], h=0.1, bz2=s["bperp2"])
    return m10.dominance_ratio(sol.k_history), sol.k


def full_row_eigenvalues(h=0.25, n_modes=3):
    """The first eigenvalues k1 > k2 > k3 of the FULL row (reflector | fuel |
    whole trap | fuel | reflector, phi = 0 on both outer faces), two-group
    cell-centred finite differences, dense generalized eigenproblem. The
    half-row model (reflective trap centre) keeps only the symmetric modes;
    the full row also has antisymmetric (side-to-side) modes."""
    s = core_spec()
    mats = [m for m, _ in core_regions()]
    widths = [s["refl"], s["fuel"], 2 * s["trap_half"], s["fuel"], s["refl"]]
    order = [mats[2], mats[1], mats[0], mats[1], mats[2]]
    cells = []
    for m, w in zip(order, widths):
        n = int(round(w / h))
        cells += [(m, w / n)] * n
    n = len(cells)
    b2 = s["bperp2"]
    A = np.zeros((2 * n, 2 * n))
    F = np.zeros((2 * n, 2 * n))
    for g in (0, 1):
        D = np.array([(m.D1, m.D2)[g] for m, _ in cells])
        w = np.array([dx for _, dx in cells])
        rem = np.array([(m.Sr1 + m.D1 * b2) if g == 0 else (m.Sa2 + m.D2 * b2)
                        for m, _ in cells])
        o = g * n
        for i in range(n):
            A[o + i, o + i] += rem[i] * w[i]
            for j in (i - 1, i + 1):
                if 0 <= j < n:
                    c = 1.0 / (w[i] / (2 * D[i]) + w[j] / (2 * D[j]))
                else:
                    c = 2 * D[i] / w[i]          # phi = 0 at the outer face
                A[o + i, o + i] += c
                if 0 <= j < n:
                    A[o + i, o + j] -= c
    w = np.array([dx for _, dx in cells])
    for i, (m, dx) in enumerate(cells):
        A[n + i, i] -= m.S12 * dx                # fast -> thermal source
        F[i, i] = m.nSf1 * dx                    # fission into the fast group
        F[i, n + i] = m.nSf2 * dx
    ev = np.linalg.eigvals(np.linalg.solve(A, F))
    ev = np.sort(ev.real[np.abs(ev.imag) < 1e-12])[::-1]
    return ev[:n_modes], n


# [start: solve]
def converged_at(h, band_gens=50, z=2.0, run=5):
    """First generation from which `run` consecutive entropies lie within
    mean +- z sd of the last band_gens generations (the settled band)."""
    tail = h[-band_gens:]
    m, s = tail.mean(), tail.std(ddof=1)
    inside = np.abs(np.asarray(h) - m) <= z * s
    for i in range(len(h) - run + 1):
        if inside[i:i + run].all():
            return i + 1
    return len(h)
# [end: solve]


def main():
    geom = row_geom()
    n, gens, bins, seed = reg("ch16.mc_entropy")
    runs = {}
    for start in ("uniform", "left"):
        runs[start] = model.run_k(geom, n, gens, 0, seed, n_bins=bins, start=start)
    dr, kfd = dominance()
    r = Report()
    r.line("WE 16-10: Shannon entropy of the fission source, 1-D core row")
    r.kv("histories per generation, generations", f"{n}, {gens}")
    r.kv("entropy bins over the row", bins, "d")
    r.kv("maximum entropy log2(bins)", math.log2(bins), ".4f", "bits")
    fuel_bins = bins * core_spec()["fuel"] / geom.edges[-1]
    r.kv("bins covering the fuel", fuel_bins, ".2f")
    r.kv("dominance ratio k2/k1 (diffusion)", dr, ".4f")
    r.kv("generations to cut an error 100x", math.log(0.01) / math.log(dr), ".1f")
    ev, ncell = full_row_eigenvalues()
    r.line("Full row (both sides, phi = 0 on both outer faces, h = 0.25 cm):")
    r.kv("k1, k2 (antisymmetric), k3", f"{ev[0]:.5f}, {ev[1]:.5f}, {ev[2]:.5f}")
    r.kv("dominance k2/k1, full row", ev[1] / ev[0], ".4f")
    r.kv("symmetric ratio k3/k1, full row", ev[2] / ev[0], ".4f")
    r.kv("generations to cut a tilt 100x", math.log(0.01) / math.log(ev[1] / ev[0]), ".1f")
    rows = []
    for g in (1, 2, 3, 5, 8, 10, 15, 20, 30, 50, 100, 150):
        rows.append([g, runs["uniform"].entropy[g - 1], runs["left"].entropy[g - 1],
                     runs["uniform"].k_all[g - 1], runs["left"].k_all[g - 1]])
    r.table(["gen", "H uniform", "H left", "k uniform", "k left"], rows,
            ["d", ".4f", ".4f", ".5f", ".5f"])
    for start in ("uniform", "left"):
        h = runs[start].entropy
        ga = converged_at(h)
        r.kv(f"first generation in the band ({start})", ga, "d")
        tail = h[-50:]
        r.kv(f"entropy mean, sd last 50 ({start})", f"{tail.mean():.4f}, {tail.std(ddof=1):.4f}")
    kl = runs["left"].k_all
    r.kv("mean k gens 1-10 (left start)", kl[:10].mean(), ".5f")
    r.kv("mean k gens 51-150 (left start)", kl[50:].mean(), ".5f")
    r.save("companion/ch16/expected/we10_entropy.txt")
    write_csv("diagrams/data/ch16-entropy.csv", ["gen", "H_uniform", "H_left"],
              [[i + 1, runs["uniform"].entropy[i], runs["left"].entropy[i]] for i in range(gens)])


if __name__ == "__main__":
    main()
