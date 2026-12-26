"""Lesson 11-i-linearity: flux tilt and the dominance ratio (A-216).

Two one-group bare slabs of the same material (thickness 50 and 150 cm),
a thin absorber (A-205) at a quarter of the thickness. The first-order
flux change is a sum of the higher modes psi_m = sin(m pi x / a) with
coefficients (eq-ch11-modes)

    c_m = -2 a s psi_m(x0) psi_1(x0) / (D pi^2 (m^2 - 1)),

so the change grows with a (a loosely coupled core). The program compares
the mode sum with the finite-volume flux change and prints the tilt
phi(a/4) / phi(3a/4), the dominance ratio k_2/k_1 and first/exact worths.
"""
from __future__ import annotations

import math

import numpy as np

from common import R, model
from homayoun.report import Report
from slabs import bare_1g


# [start: solve]
def mode_coeff(m, a, s, x0, n):
    """First-order coefficient c_n of mode n (n >= 2), psi_1 amplitude 1."""
    D = m.D[0]
    p1 = math.sin(math.pi * x0 / a)
    pn = math.sin(n * math.pi * x0 / a)
    return -2 * a * s * pn * p1 / (D * math.pi ** 2 * (n * n - 1))


def first_order_flux(m, a, s, x0, x, modes):
    """psi_1 + sum_n c_n psi_n on the points x (x from the left face)."""
    f = np.sin(math.pi * x / a)
    for n in range(2, modes + 1):
        f = f + mode_coeff(m, a, s, x0, n) * np.sin(n * math.pi * x / a)
    return f
# [end: solve]


def case(m, a, width, dsa, frac, modes):
    h = R("ch11.slab_cell_cm")
    mesh = model.slab_mesh([(a, int(round(a / h)), m)])
    base = model.solve(mesh, adjoint_too=True)
    x0 = frac * a
    sel = model.layer_cells(mesh, x0, width)
    mats = [m, model.add_absorption(m, (dsa,), "layer")]
    im = mesh.imat.copy()
    im[0, sel] = 1
    p = model.perturb(base, mesh.with_mats(imat=im, mats=mats))
    x = mesh.xc()
    # normalise both fluxes to the same total fission source
    f0 = base["phi"] / base["phi"].sum()
    f1 = p["phi2"] / p["phi2"].sum()
    fo = first_order_flux(m, a, width * dsa, x0, x, modes)
    fo = fo / fo.sum()
    i1, i3 = mesh.cell(0.25 * a), mesh.cell(0.75 * a)
    tilt_ex = (f1[i1] / f0[i1]) / (f1[i3] / f0[i3])
    tilt_fo = (fo[i1] / f0[i1]) / (fo[i3] / f0[i3])
    k1 = model.bare_slab_k(m, a)
    k2 = m.nsf[0] / (m.sa[0] + m.D[0] * (2 * math.pi / a) ** 2)
    c2 = mode_coeff(m, a, width * dsa, x0, 2)
    return dict(a=a, k1=k1, dom=k2 / k1, c2=c2, tilt_ex=tilt_ex,
                tilt_fo=tilt_fo, exact=p["exact"], first=p["first"])


def main():
    m, _, _ = bare_1g()
    width, dsa = R("ch11.thin_absorber")
    t = R("ch11.tilt_slabs")
    rows = [case(m, a, width, dsa, t["x0_frac"], t["modes"]) for a in t["a_cm"]]
    r = Report()
    r.line(f"Absorber s = {width * dsa:.3f} at x0 = {t['x0_frac']:.2f} a; "
           f"D = {m.D[0]:.4f} cm")
    r.table(["a cm", "k1", "k2/k1", "c2", "tilt exact", "tilt modes",
             "first/exact"],
            [[c["a"], c["k1"], c["dom"], c["c2"], c["tilt_ex"], c["tilt_fo"],
              c["first"] / c["exact"]] for c in rows],
            [".0f", ".5f", ".4f", ".5f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("tilt = [phi'(a/4)/phi(a/4)] / [phi'(3a/4)/phi(3a/4)]")
    r.table(["a cm", "exact drho", "first order"],
            [[c["a"], c["exact"], c["first"]] for c in rows],
            [".0f", ".4e", ".4e"])
    r.kv("c3/c2 for an absorber at a/4",
         mode_coeff(m, 50.0, 1.0, 12.5, 3) / mode_coeff(m, 50.0, 1.0, 12.5, 2), ".2f")
    r.save("companion/ch11/expected/l_tilt.txt")


if __name__ == "__main__":
    main()
