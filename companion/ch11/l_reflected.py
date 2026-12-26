"""Lesson 11-b (two groups): flux and adjoint of a water-reflected slab.

Two-group slab water | core | water (A-204). Prints the spectral ratio of
flux and of importance in the core and the reflector; writes the profiles
(right half) for figure ch11-reflected.
"""
from __future__ import annotations

import numpy as np

from common import model
from homayoun.report import Report, write_csv
from slabs import reflected


# [start: solve]
def solve():
    mesh, (xl, xr), (f, w) = reflected(2)
    s = model.solve(mesh)
    x = mesh.xc() - (xl + xr) / 2              # distance from the centre
    c = mesh.cell((xl + xr) / 2)
    p1, p2 = (model.group(s["phi"], mesh, g)[0] for g in (0, 1))
    a1, a2 = (model.group(s["phia"], mesh, g)[0] for g in (0, 1))
    p1, p2 = p1 / p1[c], p2 / p1[c]            # flux: fast = 1 at the centre
    a1, a2 = a1 / a1[c], a2 / a1[c]            # importance: fast = 1 there
    pk = int(np.argmax(np.where(x > 0, p2, 0)))
    edge = mesh.cell(xr - 1e-6)
    pts = {"centre": c, "core edge": edge, "reflector peak": pk}
    rows = [(k, x[i], p2[i] / p1[i], a2[i] / a1[i], p2[i] * a2[i])
            for k, i in pts.items()]
    return s, x, (p1, p2, a1, a2), rows, (xr - xl) / 2
# [end: solve]


def main():
    s, x, (p1, p2, a1, a2), rows, half = solve()
    r = Report()
    r.kv("k (two groups)", s["k"], ".6f")
    r.line("Ratios (fast flux and fast importance = 1 at the centre):")
    r.table(["point", "x cm", "phi2/phi1", "phi2+/phi1+", "phi2 phi2+"],
            [list(t) for t in rows], ["s", ".2f", ".3f", ".3f", ".3f"])
    r.line()
    r.line("Infinite fuel medium (no leakage), by hand:")
    f = reflected(2)[2][0]
    kinf = model.kinf_two_group(f)
    sr = f.s[0][1]
    r.kv("k_inf", kinf, ".5f")
    r.kv("phi2/phi1 = S12/Sa2", sr / f.sa[1], ".4f")
    r.kv("phi2+/phi1+ = nSf2/(k_inf Sa2)", f.nsf[1] / (kinf * f.sa[1]), ".4f")
    r.line(f"  fuel: Sa1 {f.sa[0]:.5f}, S12 {sr:.5f}, Sa2 {f.sa[1]:.5f}, "
           f"nSf1 {f.nsf[0]:.5f}, nSf2 {f.nsf[1]:.5f}")
    r.save("companion/ch11/expected/l_reflected.txt")
    keep = x >= 0
    write_csv("diagrams/data/ch11-reflected.csv", ["x", "p1", "p2", "a1", "a2"],
              [[xi, u, v, w, z] for xi, u, v, w, z, k in
               zip(x, p1, p2, a1, a2, keep) if k])


if __name__ == "__main__":
    main()
