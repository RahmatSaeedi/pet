"""Lesson 11-e-terms: the four first-order terms in the two-group
water-reflected slab (A-204, A-217).

Thin layers (A-217 layer width) at the core centre and at the thermal-flux
peak of the reflector carry their own copy of the material, so that one
constant of one layer can be changed (model.drho_terms needs an identical
material map). Perturbations: extra thermal absorption dSa2, and extra
transfer (fast -> thermal, Sigma_12) dS12. For each: the leakage, absorption,
transfer and fission terms of eq-ch11-term-*, their sum, the exact drho, and
the importance difference phi2+ - phi1+ at the layer (transfer term sign).
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from common import R, model
from homayoun.report import Report
from slabs import reflected


def layered(mesh, centres, width):
    """Copy of the mesh where each layer has its own copy of its material."""
    mats = list(mesh.mats)
    im = mesh.imat.copy()
    ids = []
    for c in centres:
        sel = model.layer_cells(mesh, c, width)
        m0 = mats[im[0][mesh.cell(c)]]
        mats.append(replace(m0, name=m0.name + "-layer"))
        im[0, sel] = len(mats) - 1
        ids.append(len(mats) - 1)
    return mesh.with_mats(imat=im, mats=mats), ids


def changed(mesh, mid, dsa2=0.0, dsr=0.0, fd1=1.0, fd2=1.0):
    """Copy with one layer material changed: extra thermal absorption,
    extra transfer, and D1, D2 multiplied by fd1, fd2."""
    mats = list(mesh.mats)
    m = mats[mid]
    s = ((0.0, m.s[0][1] + dsr), (0.0, 0.0))
    mats[mid] = replace(m, sa=(m.sa[0], m.sa[1] + dsa2), s=s,
                        D=(m.D[0] * fd1, m.D[1] * fd2))
    return mesh.with_mats(mats=mats)


# [start: solve]
def solve():
    mesh0, (xl, xr), _ = reflected(2)
    base0 = model.solve(mesh0)
    x = mesh0.xc()
    p2 = model.group(base0["phi"], mesh0, 1)[0]
    peak = x[int(np.argmax(np.where(x > xr, p2, 0)))]
    lp = R("ch11.lesson_perturbations")
    w = lp["layer_cm"]
    centre = (xl + xr) / 2
    edge = xr - w / 2                       # last half centimetre of fuel
    mesh, ids = layered(mesh0, [centre, edge, peak], w)
    base = model.solve(mesh)
    g = [model.group(base["phi"], mesh, k)[0] for k in (0, 1)]
    a = [model.group(base["phia"], mesh, k)[0] for k in (0, 1)]
    c = mesh.cell(centre)
    cases = [("centre", 0, centre, "dSa2", dict(dsa2=lp["dsa2"])),
             ("centre", 0, centre, "dS12", dict(dsr=lp["dsr"])),
             ("refl peak", 2, peak, "dSa2", dict(dsa2=lp["dsa2"])),
             ("refl peak", 2, peak, "dS12", dict(dsr=lp["dsr"])),
             ("core edge", 1, edge, "D1 +5%", dict(fd1=1.05)),
             ("core edge", 1, edge, "D2 +5%", dict(fd2=1.05))]
    rows, pts = [], {}
    for place, k, xc, kind, kw in cases:
        m2 = changed(mesh, ids[k], **kw)
        t = model.drho_terms(base, m2)
        ex = model.perturb(base, m2)["exact"]
        rows.append((place, kind, t["leakage"], t["absorption"],
                     t["removal"], sum(t.values()), ex))
        i = model.layer_cells(mesh, xc, w)       # cells of the layer
        pts[place] = (mesh.xc()[i].mean() - centre, g[0][i].mean() / g[0][c],
                      g[1][i].mean() / g[0][c], a[0][i].mean() / a[0][c],
                      a[1][i].mean() / a[0][c])
    return base, rows, pts
# [end: solve]


def main():
    base, rows, pts = solve()
    lp = R("ch11.lesson_perturbations")
    r = Report()
    r.kv("k (two groups, layered copy)", base["k"], ".6f")
    r.kv("layer width", lp["layer_cm"], ".2f", "cm")
    r.kv("dSa2, dS12", f"{lp['dsa2']:g}, {lp['dsr']:g}", "", "1/cm")
    r.line("Terms in pcm (the fission term is 0):")
    r.table(["layer", "change", "leakage", "absorb", "transfer", "sum",
             "exact"],
            [[p, k, 1e5 * l + 0.0, 1e5 * a + 0.0, 1e5 * m + 0.0, 1e5 * s,
              1e5 * e] for p, k, l, a, m, s, e in rows],
            ["s", "s", ".2f", ".2f", ".2f", ".2f", ".2f"])
    r.line()
    r.line("Layer means of flux and importance (phi1 = phi1+ = 1 at the centre):")
    r.table(["layer", "centre cm", "phi1", "phi2", "phi1+", "phi2+"],
            [[p] + list(v) for p, v in pts.items()],
            ["s", ".2f", ".4f", ".4f", ".4f", ".4f"])
    mesh = base["mesh"]
    i = mesh.cell(rows_centre := mesh.x0 + sum(mesh.dx) / 2)
    P = model.norm_production(base)
    scale = (model.group(base["phi"], mesh, 0)[0][i]
             * model.group(base["phia"], mesh, 0)[0][i])
    r.kv("P = <phi+, F phi>, same scale", P / scale, ".3f")
    r.save("companion/ch11/expected/l_terms.txt")


if __name__ == "__main__":
    main()
