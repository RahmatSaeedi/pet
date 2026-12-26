"""Lessons 16-f-why, 16-f-anm, 16-f-twogroup, 16-f-adf: core solvers.

Outputs (companion/ch16/expected/): l_fdcost (finite differences on the core
row and 3-D cost), l_anm (one-group bare slab: one-node nodal vs FD by
hand), l_nodal2g (two-group nodal on the core row, the node matrix and its
modes), l_adf (equivalence theory demonstration, A-306).
"""
from __future__ import annotations

import math

import numpy as np

from common import core_nodes, core_regions, core_spec, eir, load, model, reg
from homayoun.report import Report

m10 = load(10, "model")


def nodal_k():
    return model.nodal_solve(core_nodes(8.1))["k"]


def fd(h):
    s = core_spec()
    return m10.fd_solve([(m, w) for m, w in core_regions()], h=h, bz2=s["bperp2"])


def trap_fuel(sol):
    return sol.average(sol.phi2, sol.region == 0) / sol.average(sol.phi2, sol.region == 1)


def fuel_modes():
    """Eigenvalues of the fuel node matrix at the exact k: (+mu^2, -nu^2)."""
    f, b2 = eir("fuel"), core_spec()["bperp2"]
    nd = model.node_from_2g(8.1, f.D1, f.D2, f.Sa1 + f.D1 * b2, f.Sa2 + f.D2 * b2,
                            f.S12, f.nSf1, f.nSf2)
    lam = np.linalg.eigvals(np.linalg.solve(np.diag(nd.D), nd.F / nodal_k() - nd.Sig))
    return sorted(lam.real, reverse=True)


# ------------------------------------------------------------------ l_fdcost
def out_fdcost():
    kn = nodal_k()
    r = Report()
    r.line("Finite differences on the 1-D core row vs the exact nodal k")
    r.kv("nodal k (any node size, exact in 1-D)", kn, ".6f")
    rows = []
    prev = None
    for h in list(reg("ch16.nodal_sizes")) + [0.5, 0.25, 0.1, 0.05]:
        sol = fd(h)
        err = (sol.k - kn) / kn * 1e5
        p = (model.observed_order(abs(prev[1]), abs(err), prev[0] / h)
             if prev else float("nan"))
        rows.append([h, len(sol.x), sol.k, err, p, trap_fuel(sol)])
        prev = (h, err)
    r.table(["h cm", "cells", "k FD", "dk/k 1e-5", "order", "trap/fuel phi2"], rows,
            [".4f", "d", ".6f", "+.1f", ".2f", ".4f"])
    r.line("dk/k = (k - k nodal)/k nodal, in units of 1e-5")
    # the chord between two cell means against the slope at the common face
    lam = fuel_modes()
    r.line()
    r.line("Face current of finite differences / exact current, one fuel mode")
    r.line("(the unknown of the program is the mean flux of a cell)")
    r.kv("transient mode, 1/nu", 1 / math.sqrt(-lam[1]), ".4f", "cm")
    r.kv("fundamental mode, 1/mu", 1 / math.sqrt(lam[0]), ".4f", "cm")
    rows = []
    for h in list(reg("ch16.nodal_sizes")) + [0.5, 0.25]:
        y = 0.5 * h * math.sqrt(-lam[1])
        t = 0.5 * h * math.sqrt(lam[0])
        rows.append([h, y, (math.sinh(y) / y) ** 2, 1 + y * y / 3, t, (math.sin(t) / t) ** 2])
    r.table(["h cm", "y=h/2L", "(sinh y/y)^2", "1+y^2/3", "theta", "(sin t/t)^2"], rows,
            [".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    # 3-D cost of the same mesh over the core box (6 x 8.1, 5 x 7.7, 60 cm)
    r.line()
    r.line("Cells of a 3-D mesh over the core box 48.6 x 38.5 x 60 cm, 2 groups")
    rows = []
    for h in (2.0, 1.0, 0.5, 0.25):
        n = math.ceil(48.6 / h) * math.ceil(38.5 / h) * math.ceil(60.0 / h)
        rows.append([h, n, 2 * n])
    r.table(["h cm", "cells", "unknowns"], rows, [".2f", ".3e", ".3e"])
    r.kv("nodal unknowns (25 x 24 nodes x 2 groups)", 25 * reg("ch16.nodal_axial") * 2, "d")
    r.save("companion/ch16/expected/l_fdcost.txt")


# --------------------------------------------------------------------- l_anm
def onegroup_bare():
    s11 = load(11, "slabs")
    m, a, _ = s11.bare_1g()
    return m.D[0], m.sa[0], m.nsf[0], a


def k_one_node_fd(D, sa, nsf, half, n):
    """FD (cell centred, zero flux at the outer face, symmetry at x = 0)."""
    h = half / n
    A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = sa * h
        if i > 0:
            A[i, i] += D / h
            A[i, i - 1] = -D / h
        if i < n - 1:
            A[i, i] += D / h
            A[i, i + 1] = -D / h
        else:
            A[i, i] += 2 * D / h                   # zero flux at the face
    w, _ = np.linalg.eig(np.linalg.solve(A, nsf * h * np.eye(n)))
    return float(np.max(w.real))


def out_anm():
    D, sa, nsf, a = onegroup_bare()
    half = a / 2
    B = math.pi / a
    k_ex = nsf / (sa + D * B * B)
    r = Report()
    r.line("One-group bare slab (Chapter 11 constants), symmetric half")
    r.kv("D, Sigma_a, nuSigma_f", f"{D:.4f} cm, {sa:.6f}, {nsf:.6f} 1/cm")
    r.kv("slab thickness a, half", f"{a:.1f}, {half:.1f} cm")
    r.kv("exact B = pi/a", B, ".6f", "1/cm")
    r.kv("exact leakage D B^2", D * B * B, ".6e", "1/cm")
    r.kv("exact k", k_ex, ".6f")
    th = B * half / 2
    ga = B * th / math.sin(th) ** 2
    gb = B * math.cos(th) / math.sin(th)
    r.line()
    r.line("One node of width a/2 at the exact k: theta = B h/2 = pi/4")
    r.kv("theta", th, ".6f")
    r.kv("g_a = B theta / sin^2 theta", ga, ".6f", "1/cm")
    r.kv("g_b = B cot theta", gb, ".6f", "1/cm")
    r.kv("D g_a / h (node leakage per flux)", D * ga / half, ".6e", "1/cm")
    res1 = model.nodal_solve([model.Node(half, np.array([D]), np.array([[sa]]),
                                         np.array([[nsf]]))])
    res2 = model.nodal_solve([model.Node(half / 2, np.array([D]), np.array([[sa]]),
                                         np.array([[nsf]])) for _ in range(2)])
    r.kv("nodal k, 1 node", res1["k"], ".6f")
    r.kv("nodal k, 2 nodes", res2["k"], ".6f")
    r.line()
    rows = []
    for n in (1, 2, 4, 8, 16, 32):
        k = k_one_node_fd(D, sa, nsf, half, n)
        rows.append([n, half / n, k, (k - k_ex) / k_ex * 1e5])
    r.table(["FD cells", "h cm", "k FD", "dk/k 1e-5"], rows, ["d", ".4f", ".6f", "+.1f"])
    r.kv("FD 1 cell leakage 2D/h^2", 2 * D / half ** 2, ".6e", "1/cm")
    r.kv("  relative to the exact leakage", 2 * D / half ** 2 / (D * B * B), ".4f")
    r.kv("  (sin theta/theta)^2, mean-value chord", (math.sin(th) / th) ** 2, ".4f")
    r.save("companion/ch16/expected/l_anm.txt")


# ----------------------------------------------------------------- l_nodal2g
def out_nodal2g():
    s = core_spec()
    b2 = s["bperp2"]
    r = Report()
    r.line("Two-group analytic nodal method on the 1-D core row")
    rows = []
    for hn in (8.1, 4.05, 2.025):
        nodes = core_nodes(hn)
        res = model.nodal_solve(nodes)
        rows.append([hn, len(nodes), res["k"], res["iterations"]])
    r.table(["node cm", "nodes", "k nodal", "outer its"], rows, [".3f", "d", ".8f", "d"])
    # the node matrix of a fuel node at the converged k
    f = eir("fuel")
    k = rows[0][2]
    nd = model.node_from_2g(8.1, f.D1, f.D2, f.Sa1 + f.D1 * b2, f.Sa2 + f.D2 * b2,
                            f.S12, f.nSf1, f.nSf2)
    M = np.linalg.solve(np.diag(nd.D), nd.F / k - nd.Sig)
    lam, V = np.linalg.eig(M)
    order = np.argsort(-lam.real)
    lam, V = lam[order].real, V[:, order].real
    V = V / V[0]
    A, Bm, _ = model.half_node_matrices(nd.D, nd.Sig, nd.F, k, 8.1)
    r.line()
    r.line(f"Fuel node 8.1 cm at k = {k:.6f}: M = D^-1 (F/k - Sigma)")
    r.kv("B_perp^2 (A-302, ch16.core_row)", b2, ".4e", "1/cm2")
    r.line("  Sigma diagonal = Sa1 + S12 + D1 B_perp^2, Sa2 + D2 B_perp^2")
    r.line("  M = [[%+.6e, %+.6e], [%+.6e, %+.6e]] 1/cm2" % (M[0, 0], M[0, 1], M[1, 0], M[1, 1]))
    r.kv("eigenvalue 1 (mu^2, cosine mode)", lam[0], "+.6e", "1/cm2")
    r.kv("eigenvalue 2 (-nu^2, hyperbolic)", lam[1], "+.6e", "1/cm2")
    r.kv("mode 1 phi2/phi1", V[1, 0], ".5f")
    r.kv("mode 2 phi2/phi1", V[1, 1], ".5f")
    r.kv("1/mu, 1/nu", f"{1 / math.sqrt(lam[0]):.3f}, {1 / math.sqrt(-lam[1]):.3f} cm")
    r.line("  A = [[%.5e, %.5e], [%.5e, %.5e]] (no unit)" % (A[0, 0], A[0, 1], A[1, 0], A[1, 1]))
    r.line("  B = [[%.5e, %.5e], [%.5e, %.5e]] (no unit)" % (Bm[0, 0], Bm[0, 1], Bm[1, 0], Bm[1, 1]))
    r.kv("FD limit 2D/h, groups 1, 2", f"{2 * f.D1 / 8.1:.5e}, {2 * f.D2 / 8.1:.5e}")
    r.save("companion/ch16/expected/l_nodal2g.txt")


# --------------------------------------------------------------------- l_adf
def faces_from_fd(sol, face_x):
    """Heterogeneous face fluxes and net currents (+x) of a cell-centred FD
    solution at the given face positions (FD coupling, so balances hold)."""
    out = []
    D1 = np.array([sol.mats[i].D1 for i in sol.region])
    D2 = np.array([sol.mats[i].D2 for i in sol.region])
    w = np.diff(sol.edges)
    for xf in face_x:
        e = int(np.argmin(np.abs(sol.edges - xf)))
        vals = []
        for D, p in ((D1, sol.phi1), (D2, sol.phi2)):
            if e == 0:
                vals.append((p[0], 0.0))
                continue
            if e == len(sol.edges) - 1:
                Jr = 2 * D[-1] * p[-1] / w[-1]
                vals.append((0.0, Jr))
                continue
            l, rr = e - 1, e
            J = (p[l] - p[rr]) / (w[l] / (2 * D[l]) + w[rr] / (2 * D[rr]))
            vals.append((p[l] - J * w[l] / (2 * D[l]), J))
        out.append(vals)
    return out


def homog(sol, x0, x1, b2):
    """Flux-weighted node constants (transverse leakage inside absorption)."""
    c = (sol.x > x0) & (sol.x < x1)
    v = sol.vol[c]
    p1, p2 = sol.phi1[c], sol.phi2[c]
    ms = [sol.mats[i] for i in sol.region[c]]
    a = lambda attr, p: float(np.sum(np.array([getattr(m, attr) for m in ms]) * p * v) / np.sum(p * v))
    sa1 = float(np.sum(np.array([m.Sa1 + m.D1 * b2 for m in ms]) * p1 * v) / np.sum(p1 * v))
    sa2 = float(np.sum(np.array([m.Sa2 + m.D2 * b2 for m in ms]) * p2 * v) / np.sum(p2 * v))
    return {"D1": a("D1", p1), "D2": a("D2", p2), "Sa1": sa1, "Sa2": sa2,
            "S12": a("S12", p1), "nSf1": a("nSf1", p1), "nSf2": a("nSf2", p2),
            "pb": np.array([np.sum(p1 * v) / np.sum(v), np.sum(p2 * v) / np.sum(v)])}


def out_adf():
    fuel_w, gap, hmesh = reg("ch16.get_demo")
    s = core_spec()
    b2 = s["bperp2"]
    fuel, water = eir("fuel"), eir("water")
    pitch = fuel_w + gap
    nf = 3
    regions = []
    for i in range(nf):
        regions += [(water, gap / 2), (fuel, fuel_w), (water, gap / 2)]
    regions.append((water, 3 * pitch))
    ref = m10.fd_solve(regions, h=hmesh, bz2=b2)
    faces = [i * pitch for i in range(nf + 4)]
    fv = faces_from_fd(ref, faces)
    nodes_c = [homog(ref, faces[i], faces[i + 1], b2) for i in range(nf + 3)]
    # lattice calculation of one fuel node, reflective on both faces
    lat = m10.fd_solve([(water, gap / 2), (fuel, fuel_w), (water, gap / 2)], h=hmesh,
                       bz2=b2, outer="reflective")
    lat_c = homog(lat, 0.0, pitch, b2)
    lat_face = np.array([lat.phi1[-1], lat.phi2[-1]])   # face flux ~ last cell
    lat_f = lat_face / lat_c["pb"]

    def mk(cs, fL=None, fR=None):
        return model.node_from_2g(pitch, cs["D1"], cs["D2"], cs["Sa1"], cs["Sa2"], cs["S12"],
                                  cs["nSf1"], cs["nSf2"], fL, fR)

    def exact_adf(i, cs, k):
        nd = mk(cs)
        A, Bm, _ = model.half_node_matrices(nd.D, nd.Sig, nd.F, k, pitch)
        pb = cs["pb"]
        fl, fr = [], []
        jl = -np.array([fv[i][0][1], fv[i][1][1]])          # outward at left
        jr = np.array([fv[i + 1][0][1], fv[i + 1][1][1]])    # outward at right
        phl = np.linalg.solve(Bm, A @ pb - jl)
        phr = np.linalg.solve(Bm, A @ pb - jr)
        het_l = np.array([fv[i][0][0], fv[i][1][0]])
        het_r = np.array([fv[i + 1][0][0], fv[i + 1][1][0]])
        return het_l / phl, het_r / phr

    cases = {}
    cases["reference XS, no ADF"] = [mk(c) for c in nodes_c]
    ex = [exact_adf(i, c, ref.k) for i, c in enumerate(nodes_c)]
    cases["reference XS, exact ADF"] = [mk(c, ex[i][0], ex[i][1]) for i, c in enumerate(nodes_c)]
    lat_nodes = [mk(lat_c) for _ in range(nf)] + [mk(c) for c in nodes_c[nf:]]
    cases["lattice XS, no ADF"] = lat_nodes
    cases["lattice XS, lattice ADF"] = ([mk(lat_c, lat_f, lat_f) for _ in range(nf)]
                                        + [mk(c) for c in nodes_c[nf:]])
    ref_pow = np.array([np.sum(np.array([c["nSf1"], c["nSf2"]]) * c["pb"]) for c in nodes_c[:nf]])
    ref_pow = ref_pow / ref_pow.mean()
    r = Report()
    r.line("Equivalence theory: three fuel nodes (water gap | fuel | water gap)")
    r.kv("fuel, gap, node pitch", f"{fuel_w:.2f}, {gap:.2f}, {pitch:.2f} cm")
    r.kv("reference: heterogeneous FD, mesh", hmesh, ".3f", "cm")
    r.kv("reference k", ref.k, ".6f")
    r.line()
    r.line("Discontinuity factors (heterogeneous / homogeneous face flux)")
    r.table(["node", "fL G1", "fL G2", "fR G1", "fR G2"],
            [[f"node {i + 1}", ex[i][0][0], ex[i][0][1], ex[i][1][0], ex[i][1][1]]
             for i in range(nf + 1)], ["s", ".4f", ".4f", ".4f", ".4f"])
    r.kv("lattice ADF G1, G2 (reflective node)", f"{lat_f[0]:.4f}, {lat_f[1]:.4f}")
    r.line()
    rows = []
    for name, nds in cases.items():
        res = model.nodal_solve(nds)
        p = model.node_power(res, nds)[:nf]
        p = p / p.mean()
        err = (res["k"] - ref.k) / ref.k * 1e5
        rows.append([name, res["k"], err, float(np.max(np.abs(p - ref_pow)) * 100)])
    r.table(["nodal case", "k", "dk/k 1e-5", "max power err %"], rows,
            ["s", ".6f", "+.1f", ".3f"])
    r.kv("reference node powers", ", ".join(f"{v:.4f}" for v in ref_pow))
    r.save("companion/ch16/expected/l_adf.txt")


def main():
    out_fdcost()
    out_anm()
    out_nodal2g()
    out_adf()


if __name__ == "__main__":
    main()
