"""Lessons 16-c-libraries, 16-e-lattice, 16-e-moc, 16-e-condense: the
deterministic lattice programs (three-group teaching library A-300).

Outputs: l_library (the library), l_segment (one characteristic segment by
hand), l_moc (cell k-infinity, fluxes, convergence), l_condense
(homogenization, 3 -> 2 condensation, EIR comparison, burnup tables),
l_sensitivity (water capture +1 %).
"""
from __future__ import annotations

import math

import numpy as np

from common import (BOUNDS_3G, cell_geom, cell_library, homogenize, kinf_infinite,
                    load, model, reg)
from homayoun.report import Report, write_csv

NAMES = ["meat", "clad", "water", "extra"]


def solve_cell(lib, cells=(4, 4, 10, 4), n_mu=16):
    g = cell_geom(lib, cells)
    r = model.moc_slab(g, n_mu, tol=1e-10)
    return g, r


def region_avg(g, phi):
    """Volume-average flux of each of the four regions."""
    h = g.widths()
    out = []
    for m in range(4):
        c = g.cell_mat == m
        out.append((phi[c] * h[c, None]).sum(axis=0) / h[c].sum())
    return np.array(out)


def out_library(lib):
    r = Report()
    r.line("Three-group teaching library of the HRR LEU half cell (A-300)")
    r.line("groups: G1 > 5.53 keV, G2 0.625 eV-5.53 keV, G3 < 0.625 eV")
    rows = []
    for n in NAMES:
        m = lib[n]
        for gg in range(3):
            rows.append([n if gg == 0 else "", gg + 1, m.sig_t[gg], m.sig_a[gg],
                         m.nu_sig_f[gg], m.scat[gg, (gg + 1) % 3] if gg < 2 else m.scat[2, 1]])
    r.table(["region", "g", "Sigma_tr", "Sigma_a", "nuSigma_f", "out*"], rows,
            ["s", "d", ".5f", ".5f", ".5f", ".3e"])
    r.line("* G1->G2, G2->G3; for G3 the upscatter G3->G2 (water only)")
    r.kv("chi G1, G2", f"{lib['chi'][0]:.6f}, {lib['chi'][1]:.6f}")
    r.kv("nu U-235 G1, G2, G3", ", ".join(f"{v:.5f}" for v in lib["nu5"]))
    r.kv("nu U-238 G1", lib["nu8"], ".5f")
    r.kv("half-cell widths cm", ", ".join(f"{w:.4f}" for w in lib["widths"]))
    r.save("companion/ch16/expected/l_library.txt")


def out_segment(lib):
    """One characteristic segment in water, thermal group, by hand values."""
    w = lib["water"]
    st = w.sig_t[2]
    ell = lib["widths"][2]
    mu = 0.5
    s = ell / mu
    tau = st * s
    q = 1.0                        # emission density per unit mu (arbitrary)
    psi_in = 0.2
    out, avg = model.segment(np.array([psi_in]), q / st, np.array([tau]))
    r = Report()
    r.line("One characteristic segment: thermal group, water region")
    r.kv("Sigma_t (transport) G3", st, ".5f", "1/cm")
    r.kv("region width", ell, ".4f", "cm")
    r.kv("direction cosine mu", mu, ".2f")
    r.kv("path length s = width/mu", s, ".4f", "cm")
    r.kv("optical length tau", tau, ".5f")
    r.kv("exp(-tau)", math.exp(-tau), ".5f")
    r.kv("q/Sigma_t (flat source level)", q / st, ".5f")
    r.kv("psi in", psi_in, ".4f")
    r.kv("psi out", float(out[0]), ".5f")
    r.kv("segment average", float(avg[0]), ".5f")
    r.save("companion/ch16/expected/l_segment.txt")


def out_moc(lib):
    g, res = solve_cell(lib)
    avg = region_avg(g, res["phi"])
    r = Report()
    r.line("MOC (step characteristic) of the reflective half cell, 3 groups")
    r.kv("k-infinity", res["k"], ".5f")
    r.kv("outer iterations", res["iterations"], "d")
    r.kv("ANL EPRI-CELL k-infinity", reg("bench16.cell_kinf_leu")[0], ".5f")
    r.kv("EIR WIMS-D1 k-infinity", reg("bench16.cell_kinf_leu")[1], ".5f")
    r.line()
    r.line("Region-average flux (normalised to meat G3 = 1)")
    nm = avg / avg[0, 2]
    r.table(["region", "G1", "G2", "G3"], [[NAMES[i]] + list(nm[i]) for i in range(4)],
            ["s", ".4f", ".4f", ".4f"])
    r.kv("thermal disadvantage water/meat", nm[2, 2], ".4f")
    r.kv("fast flux ratio water/meat G1", nm[2, 0] / nm[0, 0], ".4f")
    # balance: production / absorption (reflective cell, no leakage)
    h = g.widths()
    prod = sum(np.dot(g.mats[g.cell_mat[c]].nu_sig_f, res["phi"][c]) * h[c] for c in range(g.n))
    absr = sum(np.dot(g.mats[g.cell_mat[c]].sig_a, res["phi"][c]) * h[c] for c in range(g.n))
    r.kv("production / absorption", prod / absr, ".5f")
    # absorption shares by region and group
    shares = []
    for m in range(4):
        c = g.cell_mat == m
        a = sum(g.mats[m].sig_a * res["phi"][cc] * h[cc] for cc in np.nonzero(c)[0])
        shares.append(a / absr)
    r.line()
    r.line("Share of all absorptions by region and group")
    r.table(["region", "G1", "G2", "G3"], [[NAMES[i]] + list(shares[i]) for i in range(4)],
            ["s", ".4f", ".4f", ".4f"])
    # convergence in angles and mesh
    rows = []

    def ratio(gg, rr):
        a = region_avg(gg, rr["phi"])
        return a[0, 0] / a[0, 2]
    for n_mu in (2, 4, 8, 16, 32):
        gg, rr = solve_cell(lib, n_mu=n_mu)
        rows.append(["angles", n_mu, "4,4,10,4", rr["k"], ratio(gg, rr)])
    for mult in (1, 2, 4):
        cells = tuple(c * mult for c in (1, 1, 3, 1))
        gg, rr = solve_cell(lib, cells, 16)
        rows.append(["mesh", 16, ",".join(map(str, cells)), rr["k"], ratio(gg, rr)])
    r.line()
    r.table(["study", "mu/half", "cells", "k-infinity", "meat G1/G3"], rows,
            ["s", "d", "s", ".6f", ".4f"])
    r.save("companion/ch16/expected/l_moc.txt")
    x = 0.5 * (g.edges[1:] + g.edges[:-1])
    write_csv("diagrams/data/ch16-moc-flux.csv", ["x_cm", "g1", "g2", "g3"],
              [[x[i]] + list(res["phi"][i] / avg[0, 2]) for i in range(g.n)])
    return g, res, shares


def condense(m: model.MGMat, phi: np.ndarray, groups) -> model.MGMat:
    """Condense an infinite-medium homogenized MGMat with its spectrum phi
    onto broad groups (lists of fine indices); flux-weighted, transfer
    preserved."""
    G = len(groups)
    st = np.zeros(G); nsf = np.zeros(G); chi = np.zeros(G); sc = np.zeros((G, G))
    pg = np.array([phi[gr].sum() for gr in groups])
    for a, ga in enumerate(groups):
        st[a] = sum(m.sig_t[i] * phi[i] for i in ga) / pg[a]
        nsf[a] = sum(m.nu_sig_f[i] * phi[i] for i in ga) / pg[a]
        chi[a] = sum(m.chi[i] for i in ga)
        for b, gb in enumerate(groups):
            sc[a, b] = sum(m.scat[i, j] * phi[i] for i in ga for j in gb) / pg[a]
    return model.mgmat("broad", st, sc, nsf, chi)


def out_condense(lib, g, res):
    hom = homogenize(g, res["phi"])
    k3 = kinf_infinite(hom)
    A = np.diag(hom.sig_t) - hom.scat.T
    phi_inf = np.linalg.solve(A, hom.chi)
    two = condense(hom, phi_inf, [[0, 1], [2]])
    k2 = kinf_infinite(two)
    r = Report()
    r.line("Homogenization and condensation of the half cell")
    r.kv("MOC heterogeneous k-infinity", res["k"], ".6f")
    r.kv("homogenized 3-group k-infinity", k3, ".6f")
    r.kv("condensed 2-group k-infinity", k2, ".6f")
    # two-group constants in the EIR form (D from Sigma_tr)
    sa1 = two.sig_a[0]; sa2 = two.sig_a[1]
    s12 = two.scat[0, 1]; s21 = two.scat[1, 0]
    rows = [["D1 cm", 1 / (3 * two.sig_t[0]), reg("hrr_xs2g.fuel_leu_bu0")[0]],
            ["D2 cm", 1 / (3 * two.sig_t[1]), reg("hrr_xs2g.fuel_leu_bu0")[1]],
            ["Sigma_a1", sa1, reg("hrr_xs2g.fuel_leu_bu0")[2]],
            ["Sigma_a2", sa2, reg("hrr_xs2g.fuel_leu_bu0")[3]],
            ["nuSigma_f1", two.nu_sig_f[0], reg("hrr_xs2g.fuel_leu_bu0")[4]],
            ["nuSigma_f2", two.nu_sig_f[1], reg("hrr_xs2g.fuel_leu_bu0")[5]],
            ["Sigma_12", s12, reg("hrr_xs2g.fuel_leu_bu0")[6]],
            ["k-infinity", k2, reg("hrr_xs2g.fuel_leu_bu0")[7]]]
    r.line()
    r.table(["constant", "this chain", "EIR"], rows, ["s", ".5g", ".5g"])
    r.kv("upscatter Sigma_21 (kept in k)", s21, ".3e", "1/cm")
    # burnup table (EIR rows) and interpolation at 20 %
    bus = reg("hrr_xs2g.burnups_pct")
    keys = ["fuel_leu_bu0", "fuel_leu_bu5", "fuel_leu_bu10", "fuel_leu_bu29", "fuel_leu_bu48"]
    kin = [reg(f"hrr_xs2g.{k}")[7] for k in keys]
    sa2s = [reg(f"hrr_xs2g.{k}")[3] for k in keys]
    b = 20.0
    lin = float(np.interp(b, bus, kin))
    # quadratic through 9.94, 29.29, 48.36
    xs, ys = bus[2:], kin[2:]
    quad = sum(ys[i] * np.prod([(b - xs[j]) / (xs[i] - xs[j]) for j in range(3) if j != i])
               for i in range(3))
    anl = dict((row[0], row[3]) for row in reg("hrr_lattice.kinf_burnup"))
    r.line()
    r.line("Branch/burnup table: EIR k-infinity rows (two-group constants)")
    r.table(["burnup %", "k-inf", "Sigma_a2"], [[bus[i], kin[i], sa2s[i]] for i in range(5)],
            [".2f", ".6f", ".4e"])
    r.kv("k-inf at 20 %, linear 9.94-29.29", lin, ".5f")
    r.kv("k-inf at 20 %, quadratic", quad, ".5f")
    r.kv("ANL table k-inf 15/20/25 %", f"{anl[15]:.5f}, {anl[20]:.5f}, {anl[25]:.5f}")
    r.save("companion/ch16/expected/l_condense.txt")
    return hom, two


def out_sensitivity(lib, res, shares):
    """+1 % on the water thermal absorption: hand estimate vs MOC."""
    w = lib["water"]
    sc = w.scat.copy()
    st = w.sig_t.copy()
    da = 0.01 * w.sig_a[2]
    st[2] += da                                 # absorption up, scattering kept
    lib2 = dict(lib)
    lib2["water"] = model.mgmat("water+", st, sc, w.nu_sig_f, w.chi)
    x = lib2["extra"]
    vw = reg("hrr_lattice.extra_region_vf")[0]
    st2 = x.sig_t.copy(); st2[2] += vw * da
    lib2["extra"] = model.mgmat("extra+", st2, x.scat, x.nu_sig_f, x.chi)
    k1 = solve_cell(lib2)[1]["k"]
    k0 = res["k"]
    water_share = shares[2][2] + vw * shares[3][2] * (lib["water"].sig_a[2] /
                   (vw * lib["water"].sig_a[2] + (1 - vw) * lib["clad"].sig_a[2]))
    r = Report()
    r.line("Water thermal absorption +1 %: hand estimate and MOC")
    r.kv("share of absorptions in water, G3", water_share, ".4f")
    r.kv("hand dk/k = -share x 0.01", -water_share * 0.01 * 1e5, ".1f", "pcm")
    r.kv("MOC k before", k0, ".6f")
    r.kv("MOC k after", k1, ".6f")
    r.kv("MOC dk/k", (k1 - k0) / k0 * 1e5, ".1f", "pcm")
    r.save("companion/ch16/expected/l_sensitivity.txt")


def main():
    lib = cell_library()
    out_library(lib)
    out_segment(lib)
    g, res, shares = out_moc(lib)
    out_condense(lib, g, res)
    out_sensitivity(lib, res, shares)


if __name__ == "__main__":
    main()
