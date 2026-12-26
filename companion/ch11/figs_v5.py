"""Plot data of the Chapter 11 figures that show relations between results
of the other programs, and the few extra numbers the lessons quote from them.

Every row comes from the functions of the lesson and example programs (no
new model): the two-cell reactor, the bare and the reflected slab, the
two-dimensional HRR model and the target strengths. Numbers that a lesson
prints are also written to expected/figs_v5.txt.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse.linalg as spla

from common import R, model, axial, hrr_solution
from homayoun.report import Report, write_csv
from l_linearity import layer_mesh
from l_stationary import weighted
from l_terms import solve as terms_solve
from l_thin import worth as sheet_worth
from l_tilt import first_order_flux
from l_twobox import eigen, generations
from slabs import bare_1g, reflected
from targets import target

D = "diagrams/data/ch11-"


# ---------------------------------------------------------------- two cells

def descendants(r: Report):
    M = R("ch11.twobox_matrix")
    n = 8
    pc, pe = generations(M, (1, 0), n), generations(M, (0, 1), n)
    write_csv(D + "descendants.csv", ["g", "c", "e", "ratio"],
              [[g, pc[g].sum(), pe[g].sum(), pe[g].sum() / pc[g].sum()]
               for g in range(n + 1)])


def two_cell_weights(r: Report):
    """First-order change of k with three weights: u (left eigenvector),
    v (the population itself) and 1, for an absorber that removes the
    fraction eps of the children of one cell."""
    M = np.array(R("ch11.twobox_matrix"), float)
    k, _, v, u = eigen(M)
    w = {"u": np.array(u), "v": np.array(v), "1": np.ones(2)}
    v = np.array(v)
    r.line("Two-cell reactor: estimate of dk / exact dk for three weights")
    rows, curve = [], []
    for eps in (0.001, 0.01, 0.1, 0.5):
        for j, name in ((0, "centre"), (1, "edge")):
            Mp = M.copy()
            Mp[:, j] *= 1 - eps
            ex = eigen(Mp)[0] - k
            est = [float(x @ ((Mp - M) @ v) / (x @ v)) / ex for x in w.values()]
            rows.append([name, eps, ex] + est)
    r.table(["cell", "eps", "exact dk", "w = u", "w = v", "w = 1"], rows,
            ["s", ".3f", ".3e", ".4f", ".4f", ".4f"])
    r.line()
    write_csv(D + "weights.csv", ["eps", "u", "v", "one"],
              [t[1:2] + t[3:] for t in rows if t[0] == "edge"])


# ---------------------------------------------------------------- slabs

def order(r: Report):
    """Error of the first-order estimate against the strength of a thermal
    layer at the centre of the reflected slab, for three weights."""
    mesh, (xl, xr), _ = reflected(2)
    s = model.solve(mesh)
    width = R("ch11.thin_absorber")[0]
    ws = [s["phia"], s["phi"], np.ones_like(s["phi"])]
    rows = []
    for d in (1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1):
        m2 = layer_mesh(mesh, (xl + xr) / 2, width, d)
        p = model.perturb(s, m2)
        rows.append([-1e5 * p["exact"]]
                    + [100 * abs(weighted(s, p["A2"], p["F2"], w) / p["exact"] - 1)
                       for w in ws])
    write_csv(D + "order.csv", ["worth", "adj", "flux", "one"], rows)
    r.line("Reflected slab, centre layer: error of the estimate in %")
    r.table(["worth pcm", "w = phi+", "w = phi", "w = 1"], rows,
            [".1f", ".3f", ".1f", ".1f"])
    r.line()


def two_flux(r: Report):
    """Flux of the bare slab without and with an absorbing sheet at the
    centre, both for the same total fission source."""
    m, a, _ = bare_1g()
    s = 0.25
    _, _, B, _ = sheet_worth(m, a, s)
    x = np.linspace(-a / 2, a / 2, 201)
    f0 = np.cos(math.pi * x / a)
    f1 = np.sin(B * (a / 2 - np.abs(x)))
    f1 = f1 * np.trapezoid(f0, x) / np.trapezoid(f1, x)
    write_csv(D + "twoflux.csv", ["x", "f0", "f1", "d"],
              [list(t) for t in zip(x, f0, f1, f1 - f0)])
    mid = len(x) // 2
    r.kv("flux at the sheet (s = 0.25) / before", f1[mid] / f0[mid], ".3f")
    r.kv("largest rise elsewhere / centre", float((f1 - f0).max()), ".3f")
    r.line()


def response(r: Report):
    """Response shape of a small detector at 5 cm from the left face of the
    bare slab for three k_s, against the adjoint flux."""
    m, a, mesh = bare_1g()
    b = model.solve(mesh)
    x = mesh.xc()
    det = np.zeros(mesh.n)
    det[mesh.cell(5.0)] = 1.0
    shapes = []
    for ks in (0.5, 0.95, 0.999):
        M = (b["A"] - b["F"] * (ks / b["k"])).T.tocsc()
        psi = spla.spsolve(M, det)
        shapes.append(psi / psi.max())
    pa = b["phia"] / b["phia"].max()
    write_csv(D + "response.csv", ["x", "adj", "psi0", "psi1", "psi2"],
              [list(t) for t in zip(x, pa, *shapes)])
    r.line("Detector at 5 cm: position of the largest response, and the")
    r.line("largest difference from the adjoint flux (both scaled to 1)")
    r.table(["k_s", "x of maximum cm", "max difference"],
            [[ks, x[int(np.argmax(sh))], float(np.abs(sh - pa).max())]
             for ks, sh in zip((0.5, 0.95, 0.999), shapes)],
            [".3f", ".1f", ".3f"])
    r.line()


def terms(r: Report):
    _, rows, _ = terms_solve()
    write_csv(D + "terms.csv", ["i", "v"],
              [[i + 1, 1e5 * t[5]] for i, t in enumerate(rows)])


def tilt(r: Report):
    """Flux after / flux before for an absorber at a quarter of the width of
    a 50 cm and a 150 cm slab (same total fission source)."""
    m, _, _ = bare_1g()
    width, dsa = R("ch11.thin_absorber")
    h = R("ch11.slab_cell_cm")
    cols = []
    for a in R("ch11.tilt_slabs")["a_cm"]:
        mesh = model.slab_mesh([(a, int(round(a / h)), m)])
        b = model.solve(mesh)
        sel = model.layer_cells(mesh, a / 4, width)
        im = mesh.imat.copy()
        im[0, sel] = 1
        p = model.perturb(b, mesh.with_mats(
            imat=im, mats=[m, model.add_absorption(m, (dsa,), "layer")]))
        ratio = (p["phi2"] / p["phi2"].sum()) / (b["phi"] / b["phi"].sum())
        xs = mesh.xc() / a
        grid = np.linspace(0.01, 0.99, 99)
        cols.append(np.interp(grid, xs, ratio))
    write_csv(D + "tilt.csv", ["x", "r50", "r150"],
              [list(t) for t in zip(grid, *cols)])
    r.line("Flux after / before at a/4 and 3a/4")
    r.table(["a cm", "at a/4", "at 3a/4"],
            [[a, c[24], c[74]] for a, c in zip(R("ch11.tilt_slabs")["a_cm"], cols)],
            [".0f", ".3f", ".3f"])
    r.line()


# ---------------------------------------------------------------- the core

def positions_data(r: Report):
    from we7_positions import solve as pos_solve
    rows = pos_solve()
    p1 = rows[0]
    out = [[i + 1, t[1] / p1[1], t[2], t[3] / p1[3], t[5] / p1[5], t[6] / p1[6]]
           for i, t in enumerate(rows)]
    write_csv(D + "positions.csv", ["i", "flux", "imp", "worth", "prod", "merit"], out)
    r.line("Lu target, relative to P1")
    r.table(["pos", "flux", "importance", "worth", "production", "prod/pcm"],
            [[f"P{int(t[0])}"] + t[1:] for t in out],
            ["s", ".3f", ".3f", ".3f", ".3f", ".2f"])
    p3, p4 = out[2], out[3]
    r.kv("P4 / P3: thermal flux", p4[1] / p3[1], ".2f")
    r.kv("P4 / P3: thermal importance", p4[2] / p3[2], ".3f")
    r.kv("P3 / P4: worth of the Lu target", p3[3] / p4[3], ".2f")
    s = hrr_solution()
    from targets import positions
    H, delta = axial()
    ax = model.axial_factor(H, delta)
    lu = target("Lu")["s"]
    for p in ("P1", "P3", "P4"):
        xy = positions(s["mesh"])[p]
        th = model.point_worth(s, xy, (0.0, lu[1]), ax)
        fa = model.point_worth(s, xy, (lu[0], 0.0), ax)
        r.kv(f"Lu at {p}: thermal, fast part",
             f"{model.pcm(th):.3f}, {model.pcm(fa):.4f}", "", "pcm")
    r.line()


def onegroup(r: Report):
    from we11_onegroup import solve as og
    _, _, rel = og()
    write_csv(D + "onegroup.csv", ["i", "g2", "sq", "g1"],
              [[i, *t[1:]] for i, t in enumerate(rel[1:], start=2)])


def sens(r: Report):
    from l_sensitivity import solve as ss
    _, rows = ss()
    rows = sorted(rows, key=lambda t: abs(t[1]))
    write_csv(D + "sens.csv", ["i", "s"], [[i + 1, t[1]] for i, t in enumerate(rows)])
    r.line("Order of the bars in ch11-sens, from below:")
    r.line("  " + ", ".join(t[0] for t in rows[:6]) + ",")
    r.line("  " + ", ".join(t[0] for t in rows[6:]))
    r.line()


def strengths(r: Report):
    r.line("Absorption strength of the targets and the thermal strength per g")
    rows = []
    for nm in ("Lu", "Cu", "Te"):
        t = target(nm)
        rows.append([nm, t["mass_g"], t["s"][0], t["s"][1],
                     t["s"][1] / t["mass_g"]])
    r.table(["target", "mass g", "s1 cm2", "s2 cm2", "s2/mass"], rows,
            ["s", ".3g", ".3e", ".4f", ".4f"])
    r.line()


def axial_shape(r: Report):
    H, delta = axial()
    Ht = H + 2 * delta
    z = np.linspace(-H / 2, H / 2, 121)
    c = np.cos(math.pi * z / Ht)
    write_csv(D + "axial.csv", ["z", "c", "c2"], [list(t) for t in zip(z, c, c * c)])


def mc_pairs(r: Report):
    """The ten Monte Carlo pairs of WE 11-4 one by one (same slabs, same
    seeds as we4_mc.solve), in pcm, for the plot of the replicates."""
    from we4_mc import slabs
    run = R("ch11.mc_run")
    n, ina, act, rep, seed = (run[k] for k in
                              ("n", "inactive", "active", "replicates", "seed"))
    base, pert = slabs()
    ref = [model.batch_stats(model.mc_keff(base, n, ina, act, seed + i)[0])
           for i in range(rep)]
    rows = []
    for j, sl in enumerate(pert):
        for i in range(rep):
            k, s = model.batch_stats(
                model.mc_keff(sl, n, ina, act, seed + 1000 * (j + 1) + i)[0])
            v, e = model.drho_from_k(*ref[i], k, s)
            rows.append([j * (rep + 2) + i + 1, -1e5 * v, 2e5 * e])
    write_csv(D + "mcpairs.csv", ["i", "w", "e2"], rows)
    r.line("Monte Carlo pairs of WE 11-4, mean worth of each ten, pcm:")
    r.line("  " + ", ".join(f"{np.mean([t[1] for t in rows[j * rep:(j + 1) * rep]]):.1f}"
                            for j in range(len(pert))))
    r.line()


def rods_data(r: Report):
    from we6_rods import solve as rs
    _, _, _, _, allp, singles = rs()
    r.kv("rods: sum of singles, together, first order",
         f"{-100 * sum(t[2] for t in singles):.2f}, {-100 * allp['exact']:.2f}, "
         f"{-100 * allp['first']:.2f}", "", "%", width=46)


def main():
    r = Report()
    for f in (descendants, two_cell_weights, order, two_flux, response, terms,
              tilt, positions_data, onegroup, sens, strengths, axial_shape,
              mc_pairs, rods_data):
        f(r)
    r.save("companion/ch11/expected/figs_v5.txt")


if __name__ == "__main__":
    main()
