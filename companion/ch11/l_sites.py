"""Chapter 11: flux and importance between the sites, and what becomes of a
thermal neutron at each site.

(a) Water beside the core, on the trap row: thermal flux, thermal importance
    and their product against the distance from the fuel, relative to the
    middle of the graphite block (P3); the lengths over which each falls by
    the factor e between P4 and P5; the place of the flux maximum.
(b) The same two quantities across the graphite block.
(c) Where a thermal neutron that starts at a site is absorbed. The thermal
    part of the matrix A is solved for a source of one neutron at the site.
(d) Thermal importance near the trap, and phi2+ / phi1+.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse.linalg as spla

from common import PITCH_X, PITCH_Y, hrr_solution, model
from homayoun.report import Report
from targets import positions
from we5_hrr_model import material_of

DEPTHS = (0.5, 1.0, 1.5, 2.5, 4.05, 5.0, 7.0, 12.15)


def fields(s):
    return [model.group(s[k], s["mesh"], g) for k in ("phi", "phia") for g in (0, 1)]


# [start: solve]
def fate(s):
    """Shares of the thermal neutrons of a site absorbed in fuel, water and
    graphite, and the share that leaves the core region through the ends."""
    mesh = s["mesh"]
    n = mesh.n
    lu = spla.splu(s["A"][n:, n:].tocsc())           # thermal part of A
    V = mesh.volumes()
    sa = np.array([m.sa[1] for m in mesh.mats])[mesh.imat.ravel()]
    D = np.array([m.D[1] for m in mesh.mats])[mesh.imat.ravel()]
    where = material_of(mesh)
    rows = []
    for p, xy in positions(mesh).items():
        src = np.zeros(n)
        src[mesh.cell(*xy)] = 1.0
        phi = lu.solve(src)
        a = sa * phi * V
        rows.append([p] + [100 * a[where == m].sum() for m in ("fuel", "water", "graphite")]
                    + [100 * (D * mesh.bz2 * phi * V).sum()])
    return rows
# [end: solve]


def water_row(s):
    mesh = s["mesh"]
    _, f2, _, a2 = fields(s)
    pos = positions(mesh)
    face = pos["P4"][0] - PITCH_X / 2
    y = pos["P4"][1]
    ref = (model.interp(f2, mesh, *pos["P3"]), model.interp(a2, mesh, *pos["P3"]))
    rows = []
    for d in DEPTHS:
        f = model.interp(f2, mesh, face + d, y) / ref[0]
        a = model.interp(a2, mesh, face + d, y) / ref[1]
        rows.append([d, f, a, f * a])
    d = np.linspace(0.5, 7.0, 651)
    fine = [model.interp(f2, mesh, face + t, y) for t in d]
    return rows, float(d[int(np.argmax(fine))])


def lengths(s):
    """Distance over which a quantity falls by e, from its values at P4, P5."""
    mesh = s["mesh"]
    pos = positions(mesh)
    (f4, a4), (f5, a5) = (model.values_at(s, *pos[p]) for p in ("P4", "P5"))
    L = lambda q: PITCH_X / math.log(q)
    return (L(f4[1] / f5[1]), L(a4[1] / a5[1]), L(f4[1] * a4[1] / (f5[1] * a5[1])))


def main():
    s = hrr_solution()
    mesh = s["mesh"]
    f1, f2, a1, a2 = fields(s)
    pos = positions(mesh)
    r = Report()
    rows, peak = water_row(s)
    r.line("(a) Water beside the core, trap row (middle of the graphite = 1)")
    r.table(["cm from fuel", "flux", "importance", "product"], rows,
            [".2f", ".3f", ".3f", ".3f"])
    r.kv("flux maximum, cm from the fuel", peak, ".1f", "cm")
    lf, la, lp = lengths(s)
    r.line("fall by the factor e between P4 and P5:")
    r.kv("thermal flux", lf, ".1f", "cm")
    r.kv("thermal importance", la, ".1f", "cm")
    r.kv("product", lp, ".1f", "cm")
    r.line()
    r.line("(b) Across the graphite block (P1 = 1)")
    x3, y3 = pos["P3"]
    r1 = (model.interp(f2, mesh, *pos["P1"]), model.interp(a2, mesh, *pos["P1"]))
    r.table(["cm from fuel", "flux", "importance"],
            [[d, model.interp(f2, mesh, x3, y3 - PITCH_Y / 2 + d) / r1[0],
              model.interp(a2, mesh, x3, y3 - PITCH_Y / 2 + d) / r1[1]]
             for d in (0.5, 2.0, PITCH_Y / 2, 6.0, 7.2)], [".2f", ".3f", ".3f"])
    r.line()
    r.line("(c) Fate of 100 thermal neutrons that start at a site")
    r.table(["site", "fuel", "water", "graphite", "ends"], fate(s),
            ["s", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    r.line("(d) Thermal importance: where it is largest, and over the fast one")
    j, i = np.unravel_index(a2.argmax(), a2.shape)
    r.kv("largest phi2+ / phi2+(P1)", a2[j, i] / r1[1], ".2f")
    r.kv("at x, y from the trap centre", f"{mesh.xc()[i]:.1f}, {mesh.yc()[j]:.1f}", "", "cm")
    j, i = np.unravel_index((f2 * a2).argmax(), a2.shape)
    r.kv("largest product: distance from P1", math.hypot(mesh.xc()[i], mesh.yc()[j]),
         ".1f", "cm")
    r.kv("largest product / product at P1", (f2 * a2)[j, i] / (r1[0] * r1[1]), ".2f")
    fuel = material_of(mesh).reshape(a2.shape) == "fuel"
    r.kv("smallest phi2+/phi1+ in fuel", float((a2 / a1)[fuel].min()), ".2f")
    trap = mesh.imat == mesh.tags["index"]["trap"]
    r.kv("phi2+/phi1+, trap mean, flux-weighted",
         float((f1 * a2)[trap].sum() / (f1 * a1)[trap].sum()), ".2f", "", 42)
    face = pos["P4"][0] - PITCH_X / 2
    r.line("phi2+/phi1+ in the water beside the core:")
    r.table(["cm from fuel", "ratio"],
            [[d, model.interp(a2, mesh, face + d, 0.0) / model.interp(a1, mesh, face + d, 0.0)]
             for d in (0.5, 1.0, 1.5, 2.0, 4.05)], [".2f", ".2f"])
    r.save("companion/ch11/expected/l_sites.txt")


if __name__ == "__main__":
    main()
