"""WE 11-2 (A): absorber worth at the centre versus the edge (phi phi+).

(a) One-group bare slab: a thin layer at x0 from the centre. First order
    gives drho ~ cos^2(pi x0/a) (eq-ch11-slab-worth); compared with the
    discrete first-order value and the re-solved (exact) value.
(b) Two-group reflected slab: the same thermal layer at the core centre,
    the core edge, the reflector thermal peak and deep in the reflector.
    The worth follows phi2 phi2+, not phi2.
"""
from __future__ import annotations

import math

import numpy as np

from common import R, model
from homayoun.report import Report, write_csv
from l_linearity import layer_mesh
from slabs import bare_1g, reflected


def one_group_layer(mesh, x0, width, dsa):
    sel = model.layer_cells(mesh, x0, width)
    mats = list(mesh.mats) + [model.add_absorption(mesh.mats[0], (dsa,), "abs")]
    im = mesh.imat.copy()
    im[0, sel] = len(mats) - 1
    return mesh.with_mats(imat=im, mats=mats)


# [start: solve]
def solve():
    width, dsa = R("ch11.thin_absorber")
    m, a, mesh = bare_1g()
    s1 = model.solve(mesh)
    part_a = []
    for frac in (0.0, 0.25, 0.45):                 # x0 / a from the centre
        x0 = a / 2 + frac * a
        p = model.perturb(s1, one_group_layer(mesh, x0, width, dsa))
        ana = model.bare_slab_point_worth(m, a, frac * a, dsa * width)
        part_a.append((frac * a, ana, p["first"], p["exact"]))
    mesh2, (xl, xr), _ = reflected(2)
    s2 = model.solve(mesh2)
    xc = (xl + xr) / 2
    f2 = model.group(s2["phi"], mesh2, 1)[0]
    a2 = model.group(s2["phia"], mesh2, 1)[0]
    x = mesh2.xc()
    peak = x[np.argmax(np.where(x > xr, f2, 0))]
    pts = {"core centre": xc, "core edge": xr - width, "reflector peak": peak,
           "reflector, 15 cm": xr + 15.0}
    ref = None
    part_b = []
    for lab, x0 in pts.items():
        p = model.perturb(s2, layer_mesh(mesh2, x0, width, dsa))
        c = mesh2.cell(x0)
        if ref is None:
            ref = (p["exact"], f2[c], f2[c] * a2[c])
        part_b.append((lab, x0 - xc, p["exact"], p["first"],
                       p["exact"] / ref[0], f2[c] / ref[1],
                       f2[c] * a2[c] / ref[2]))
    curve = [(xi - xc, f2[i] / ref[1], f2[i] * a2[i] / ref[2])
             for i, xi in enumerate(x) if xi >= xc]
    return (m, a, s1, part_a), (s2, part_b, curve)
# [end: solve]


def main():
    (m, a, s1, part_a), (s2, part_b, curve) = solve()
    r = Report()
    r.line(f"(a) one-group bare slab, a = {a:g} cm, k = {s1['k']:.6f}")
    r.table(["x0 from centre cm", "analytic", "first order", "exact"],
            [list(t) for t in part_a], [".2f", ".4e", ".4e", ".4e"])
    c, e = part_a[0][3], part_a[-1][3]
    r.kv("exact worth ratio centre/edge", c / e, ".2f")
    r.kv("cos^2 ratio", 1 / math.cos(math.pi * part_a[-1][0] / a) ** 2, ".2f")
    r.line()
    r.line(f"(b) two-group reflected slab, k = {s2['k']:.6f}")
    r.line("    (ratios relative to the layer at the core centre)")
    r.table(["position", "x cm", "exact", "first", "worth", "phi2",
             "phi2 phi2+"], [list(t) for t in part_b],
            ["s", ".2f", ".3e", ".3e", ".3f", ".3f", ".3f"])
    r.save("companion/ch11/expected/we2_centre_edge.txt")
    write_csv("diagrams/data/ch11-centre-edge.csv", ["x", "flux", "ff"],
              [list(t) for t in curve])
    write_csv("diagrams/data/ch11-centre-edge-pts.csv", ["x", "w"],
              [[t[1], t[4]] for t in part_b])


if __name__ == "__main__":
    main()
