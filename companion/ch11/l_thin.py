"""Lesson 11-b-thin: the exact worth of a thin absorber at the centre of a
one-group bare slab (A-204, A-205, A-217).

A thin layer of absorption strength s = width x dSigma_a (dimensionless) is
treated as a sheet at x = 0 (the slab runs from -a/2 to a/2). On each side
the flux is sin(B (a/2 - |x|)); the jump of the current at the sheet,
D [phi'(0+) - phi'(0-)] = s phi(0), gives tan(B a/2) = -2 D B / s
(eq-ch11-thin-root). With X = B a/2 this is X = pi - arctan(gamma X),
gamma = 4 D / (a s), solved by fixed-point iteration from X = pi/2. Then
k = nu Sigma_f / (Sigma_a + D B^2) and drho = 1/k0 - 1/k, compared with the
first-order result -2 s / (a nu Sigma_f) (eq-ch11-thin-worth) and with the
finite-volume solution of a real 0.5 cm layer (the same s).
"""
from __future__ import annotations

import math

import numpy as np

from common import R, model
from homayoun.report import Report, write_csv
from slabs import bare_1g


# [start: solve]
def root(D, a, s, steps=60):
    """X = B a / 2 from X = pi - arctan(gamma X), gamma = 4 D / (a s)."""
    c = 4 * D / (a * s)
    xs = [math.pi / 2]
    for _ in range(steps):
        xs.append(math.pi - math.atan(c * xs[-1]))
    return xs


def worth(m, a, s):
    """Exact sheet worth, first-order worth, B (1/cm)."""
    D, sa, nsf = m.D[0], m.sa[0], m.nsf[0]
    X = root(D, a, s)[-1]
    B = 2 * X / a
    k0 = model.bare_slab_k(m, a)
    k = nsf / (sa + D * B * B)
    return 1 / k0 - 1 / k, -2 * s / (a * nsf), B, k
# [end: solve]


def fv_layer(m, a, mesh, width, dsa):
    """Finite-volume worth of a layer of width `width` at the centre."""
    base = model.solve(mesh, adjoint_too=False)
    sel = model.layer_cells(mesh, a / 2, width)
    mats = [m, model.add_absorption(m, (dsa,), "layer")]
    im = mesh.imat.copy()
    im[0, sel] = 1
    A2, F2 = model.operators(mesh.with_mats(imat=im, mats=mats))
    k2, _, _ = model.power_iteration(A2, F2)
    return model.rho(k2) - model.rho(base["k"])


def main():
    m, a, mesh = bare_1g()
    width, dsa = R("ch11.thin_absorber")
    s0 = width * dsa
    D = m.D[0]
    r = Report()
    r.line(f"One-group bare slab a = {a:g} cm:")
    r.line(f"  D = {D:.4f} cm, Sa = {m.sa[0]:.6f} 1/cm, "
           f"nSf = {m.nsf[0]:.6f} 1/cm")
    r.kv("k without the sheet", model.bare_slab_k(m, a), ".6f")
    r.kv("sheet strength s (base)", s0, ".4f")
    c = 4 * D / (a * s0)
    r.kv("gamma = 4 D / (a s)", c, ".4f")
    r.line()
    r.line("Fixed-point steps X = pi - arctan(gamma X), base sheet:")
    xs = root(D, a, s0, steps=5)
    r.table(["step", "X"], [[i, x] for i, x in enumerate(xs)], ["d", ".6f"])
    r.line()
    rows = []
    for f in R("ch11.lesson_perturbations")["thin_multipliers"]:
        s = f * s0
        ex, fo, B, k = worth(m, a, s)
        fv = fv_layer(m, a, mesh, width, dsa * f)
        rows.append([s, B, k, ex, fo, fo / ex, fv])
    r.table(["s", "B 1/cm", "k", "exact drho", "first order", "first/exact",
             "0.5 cm layer"], rows,
            [".4g", ".5f", ".5f", ".4e", ".4e", ".3f", ".4e"])
    r.line()
    r.kv("B without the sheet (pi/a)", math.pi / a, ".5f", "1/cm")
    r.kv("first-order worth 5 cm from the face / at the centre",
         math.sin(math.pi * 5 / a) ** 2, ".3f", "", 54)
    r.save("companion/ch11/expected/l_thin.txt")
    # flux shapes for the figure: no sheet, base sheet x 10
    x = np.linspace(-a / 2, a / 2, 201)
    _, _, B10, _ = worth(m, a, 10 * s0)
    f0 = np.cos(math.pi * x / a)
    f10 = np.sin(B10 * (a / 2 - np.abs(x)))
    f10 = f10 * (np.trapezoid(f0, x) / np.trapezoid(f10, x))
    write_csv("diagrams/data/ch11-thin.csv", ["x", "f0", "f10"],
              [[xi, u, v] for xi, u, v in zip(x, f0, f10)])


if __name__ == "__main__":
    main()
