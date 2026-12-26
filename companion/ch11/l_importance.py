"""Lesson 11-b (importance): the adjoint flux is the importance of a neutron.

One-group bare slab (A-204). The slab is made subcritical (k_s < 1) by
scaling nu Sigma_f; a unit source at x0 then produces a finite number of
fission neutrons R(x0). R is computed two ways: a forward fixed-source
solve per source position, and ONE adjoint fixed-source solve whose
solution psi(x) gives R for every x0 at once (reciprocity). As k_s -> 1
the shape of psi tends to the fundamental-mode adjoint phi+.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse.linalg as spla

from common import R, model
from homayoun.report import Report, write_csv
from slabs import bare_1g


# [start: solve]
def solve():
    m, a, mesh = bare_1g()
    base = model.solve(mesh)
    A, F = base["A"], base["F"]
    x = mesh.xc()
    probes = [a / 2, a / 4, a / 10]                   # source positions, cm
    rows, shapes = [], {}
    for ks in R("ch11.subcritical_k"):
        Fs = F * (ks / base["k"])                     # scaled nu Sigma_f
        M = (A - Fs).tocsc()
        # adjoint fixed source: (A - F)^T psi = F^T 1  -> R(x0) = psi(x0)
        psi = spla.spsolve(M.T.tocsc(), Fs.T @ np.ones(mesh.n))
        for x0 in probes:
            q = np.zeros(mesh.n)
            q[mesh.cell(x0)] = 1.0                    # one neutron per s
            phi_s = spla.spsolve(M, q)
            r_fwd = (Fs @ phi_s).sum()                # fission neutrons per s
            rows.append((ks, x0, r_fwd, psi[mesh.cell(x0)]))
        shp = psi / psi.max()
        shapes[ks] = shp
    pa = base["phia"] / base["phia"].max()
    dev = {ks: float(np.max(np.abs(s - pa))) for ks, s in shapes.items()}
    return m, a, base, x, rows, shapes, pa, dev
# [end: solve]


def main():
    m, a, base, x, rows, shapes, pa, dev = solve()
    r = Report()
    r.line(f"One-group bare slab a = {a:g} cm (collapsed fuel cell):")
    r.line(f"  D = {m.D[0]:.4f} cm, Sa = {m.sa[0]:.5f} 1/cm, "
           f"nSf = {m.nsf[0]:.5f} 1/cm")
    r.kv("k (forward)", base["k"], ".6f")
    r.kv("k (adjoint)", base["ka"], ".6f")
    r.kv("analytic k (cosine)", model.bare_slab_k(m, a), ".6f")
    r.line()
    r.line("Fission neutrons R per source neutron at x0 (x from the face):")
    r.table(["k_s", "x0 cm", "R forward", "R from psi(x0)"],
            [[ks, x0, rf, ra] for ks, x0, rf, ra in rows],
            [".3f", ".2f", ".5g", ".5g"])
    r.line()
    r.line("Shape of psi (max 1) against the adjoint flux phi+ (max 1):")
    r.table(["k_s", "max |psi - phi+|"], [[k, d] for k, d in dev.items()],
            [".3f", ".2e"])
    r.save("companion/ch11/expected/l_importance.txt")
    ks = list(shapes)
    write_csv("diagrams/data/ch11-importance.csv",
              ["x", "adj"] + [f"psi{i}" for i in range(len(ks))],
              [[xi, p] + [shapes[k][i] for k in ks] for i, (xi, p) in enumerate(zip(x, pa))])


if __name__ == "__main__":
    main()
