"""WE 16-4 (N): a 1-D two-group finite-difference core with power iteration.

The core row of the chapter (A-302): trap water 4.05 cm | fuel 16.2 cm |
water 24.3 cm, symmetry at the trap centre, zero flux at the outer face,
transverse leakage D B_perp^2, EIR fresh LEU constants (Chapter 10). A
short solver written for this example is checked against the Chapter 10
solver (same method) and against the exact nodal k (16-f-anm).
"""
from __future__ import annotations

import numpy as np

from common import core_nodes, core_regions, core_spec, load, model
from homayoun.report import Report


# [start: solve]
def fd_row(h, tol=1e-10):
    s = core_spec()
    cells = [m for m, w in core_regions() for _ in range(int(round(w / h)))]
    n = len(cells)
    D = np.array([[m.D1, m.D2] for m in cells])
    rem = np.array([[m.Sa1 + m.S12, m.Sa2] for m in cells]) + D * s["bperp2"]
    A = [np.diag(rem[:, g] * h) for g in range(2)]
    for g in range(2):
        for i in range(n - 1):                  # coupling of cells i, i+1
            c = 1 / (h / (2 * D[i, g]) + h / (2 * D[i + 1, g]))
            A[g][i:i + 2, i:i + 2] += [[c, -c], [-c, c]]
        A[g][-1, -1] += 2 * D[-1, g] / h        # zero flux at the outer face
    s12 = np.array([m.S12 for m in cells]) * h
    nf = np.array([[m.nSf1, m.nSf2] for m in cells]) * h
    k, src, hist = 1.0, nf.sum(axis=1), []      # flat first guess
    while True:
        p1 = np.linalg.solve(A[0], src / k)     # fast group
        p2 = np.linalg.solve(A[1], s12 * p1)    # thermal group
        new = nf[:, 0] * p1 + nf[:, 1] * p2     # fission source
        k_new = k * new.sum() / src.sum()
        hist.append(k_new)
        if abs(k_new - k) < tol:
            return k_new, p1, p2, hist
        k, src = k_new, new
# [end: solve]


def main():
    s = core_spec()
    m10 = load(10, "model")
    kn = model.nodal_solve(core_nodes(8.1))["k"]
    r = Report()
    r.line("WE 16-4: two-group FD core row with power iteration")
    r.kv("trap / fuel / reflector cm", f"{s['trap_half']}, {s['fuel']}, {s['refl']}")
    r.kv("transverse buckling", s["bperp2"], ".4e", "1/cm2")
    k, p1, p2, hist = fd_row(1.0125)
    r.line()
    r.line("Power iteration at h = 1.0125 cm (flat first guess)")
    full = [1.0] + hist                         # k0 = 1 is the first guess
    rows = [[i, full[i], full[i] - full[i - 1]]
            for i in (1, 2, 3, 5, 10, 15, 20, len(hist))]
    r.table(["iteration", "k", "change"], rows, ["d", ".8f", "+.2e"])
    d = np.diff(hist)
    r.kv("ratio of successive changes (dominance)", float(np.median(d[3:12] / d[2:11])), ".4f")
    rows = []
    ks = {}
    for h in (2.025, 1.0125, 0.50625, 0.253125, 0.1265625):
        kk = fd_row(h)[0]
        k10 = m10.fd_solve([(m, w) for m, w in core_regions()], h=h, bz2=s["bperp2"], tol=1e-11).k
        ks[h] = kk
        rows.append([h, kk, k10, (kk - k10) / k10 * 1e5, (kk - kn) / kn * 1e5])
    r.line()
    r.line("diff and err are relative, (k - k_ref)/k_ref, in units of 1e-5")
    r.table(["h cm", "k (this solver)", "k (Ch 10)", "diff 1e-5", "err 1e-5"], rows,
            [".6f", ".8f", ".8f", "+.2e", "+.1f"])
    h1, h2 = 0.253125, 0.1265625
    kr = ks[h2] + (ks[h2] - ks[h1]) / 3.0
    r.kv("observed order (last two halvings)",
         model.observed_order(abs(ks[0.253125] - kn), abs(ks[h2] - kn)), ".3f")
    r.kv("Richardson k from the two finest", kr, ".8f")
    r.kv("exact nodal k", kn, ".8f")
    r.kv("Richardson error", (kr - kn) / kn * 1e5, "+.3f", "x 1e-5")
    # flux shape at 1.0125 cm
    x = (np.arange(len(p1)) + 0.5) * 1.0125
    trap = x < s["trap_half"]
    fuel = (x > s["trap_half"]) & (x < s["trap_half"] + s["fuel"])
    r.kv("trap/fuel average phi2 (h 1.0125)", p2[trap].mean() / p2[fuel].mean(), ".4f")
    r.kv("trap/fuel average phi1 (h 1.0125)", p1[trap].mean() / p1[fuel].mean(), ".4f")
    refl = x > s["trap_half"] + s["fuel"]
    i0 = int(np.argmax(refl))
    r.kv("phi2 first / last reflector cell", p2[i0] / p2[-1], ".1f")
    regs = [(m, w) for m, w in core_regions()]
    kb = m10.fd_solve(regs, h=1.0125, bz2=s["bperp2"], tol=1e-11).k
    kb11 = m10.fd_solve(regs, h=1.0125, bz2=1.1 * s["bperp2"], tol=1e-11).k
    r.kv("B_perp^2 x 1.1: change of k (h 1.0125)", (kb11 - kb) / kb * 1e5, "+.1f", "pcm")
    regs2 = regs[:2] + [(regs[2][0], 2 * regs[2][1])]
    kr2 = m10.fd_solve(regs2, h=1.0125, bz2=s["bperp2"], tol=1e-11).k
    r.kv("reflector doubled: change of k", (kr2 - kb) / kb * 1e5, "+.2f", "pcm")
    r.save("companion/ch16/expected/we4_fd.txt")


if __name__ == "__main__":
    main()
