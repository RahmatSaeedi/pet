"""Numbers and plot data that the rewritten lessons of Chapter 16 need.

Parts (argument = one name, default all):
  path      one number on its way: water absorption from 0.3326 b to f
  condense  the hand condensation of Sigma_a1 from the homogenized 3 groups
  ourmc     the book's own continuous-energy Monte Carlo (research/
            ch09-montecarlo): k, standard error, history count, tallies
  fgroup    Bondarenko table of one group and the three interpolations
  ladder    U-238 total cross section, 100-1000 eV, with four bands
  adf       heterogeneous and homogeneous thermal flux beside a water gap
Outputs companion/ch16/expected/l_path.txt, l_homog3.txt, l_ourmc.txt and
diagrams/data/ch16-{ourmc,fgroup,fgroup-table,ladder,adf-het,adf-hom}.csv.
"""
from __future__ import annotations

import math
import os
import re
import sys

import numpy as np

import common
from common import cell_geom, cell_library, core_spec, eir, homogenize, load, model, nd16, reg
from homayoun.report import ROOT, Report, write_csv


# ------------------------------------------------------------------- path
def out_path():
    """The hand check of the last lesson: every 1/v absorber that sees one
    spectrum has its constant lowered from the 2200 m/s value by one ratio."""
    import l_puzzle
    lib = cell_library()
    c9 = load(9, "common")
    _, thick = l_puzzle.thick_constants()
    meat = c9.meat_anl("leu")
    on = c9.other_n()
    al = c9.xs("Al-27", "sigma_g")
    a5 = float(c9.uranium_thermal("U-235", "a", 0.0253))
    a8 = float(c9.uranium_thermal("U-238", "a", 0.0253))
    w = lib["widths"]
    vw, va = c9.extra_vf()
    sm = meat["N5"] * a5 + meat["N8"] * a8 + meat["NAl"] * al
    sc = on["NAl_clad"] * al
    sw = c9.water_sa_2200()
    sx = vw * sw + va * sc
    lat = [float(lib[n].sig_a[2]) for n in ("meat", "clad", "water", "extra")]
    r = Report()
    r.line("One number on its way: absorption of hydrogen and the meat share")
    r.kv("sigma_c of H-1 at 0.0253 eV", c9.xs("H-1", "sigma_g"), ".4f", "b")
    r.kv("hydrogen density in water", on["NH"], ".5f", "1/(b cm)")
    r.kv("N5, N8 of the meat", f"{meat['N5']:.6f}, {meat['N8']:.6f}")
    r.kv("sigma_a U-235, U-238 at 0.0253 eV", f"{a5:.1f}, {a8:.3f} b")
    r.kv("water volume fraction of extra", vw, ".4f")
    r.line("macroscopic absorption, 1/cm:")
    rows = [[n, x, y, y / x] for n, x, y in
            zip(("meat", "clad", "water (lattice)", "extra"), (sm, sc, sw, sx), lat)]
    rows.append(["water (thick)", sw, thick, thick / sw])
    r.table(["material", "2200 m/s", "group", "ratio"], rows, ["s", ".5f", ".5f", ".3f"])
    p = [x * y for x, y in zip((sm, sc, sw, sx), w)]
    r.kv("Sigma_a x width, 2200 m/s", ", ".join(f"{v:.6f}" for v in p))
    r.kv("meat share, 2200 m/s, flat flux", p[0] / sum(p), ".4f")
    r.save("companion/ch16/expected/l_path.txt")


# --------------------------------------------------------------- condense
def out_condense():
    lib = cell_library()
    g = cell_geom(lib)
    res = model.moc_slab(g, 16, tol=1e-10)
    hm = homogenize(g, res["phi"])
    h = g.widths()
    phi = (res["phi"] * h[:, None]).sum(axis=0)
    phi = phi / phi.sum()
    r = Report()
    r.line("Homogenized cell, three groups, and its condensation to two")
    r.kv("flux shares G1, G2, G3", ", ".join(f"{v:.5f}" for v in phi))
    r.kv("Sigma_a G1, G2, G3", ", ".join(f"{v:.6f}" for v in hm.sig_a))
    r.kv("nuSigma_f G1, G2, G3", ", ".join(f"{v:.6f}" for v in hm.nu_sig_f))
    w = phi[:2] / phi[:2].sum()
    r.kv("weights of G1, G2 in group 1", f"{w[0]:.5f}, {w[1]:.5f}")
    r.kv("Sigma_a1", float(np.dot(w, hm.sig_a[:2])), ".6f", "1/cm")
    r.kv("plain mean of the two", float(hm.sig_a[:2].mean()), ".6f", "1/cm")
    r.kv("Sigma_12 = w2 Sigma(G2->G3)", float(w[1] * hm.scat[1, 2]), ".6f", "1/cm")
    r.kv("Sigma(G2->G3)", float(hm.scat[1, 2]), ".5f", "1/cm")
    r.kv("Sigma_tr G1, G2, G3", ", ".join(f"{v:.5f}" for v in hm.sig_t))
    d1 = 1 / (3 * float(np.dot(w, hm.sig_t[:2])))
    r.kv("D1, D2 = 1/(3 Sigma_tr)", f"{d1:.4f}, {1 / (3 * hm.sig_t[2]):.4f}", unit="cm")
    r.line("k-infinity from five of the seven constants (no upscatter):")
    e = eir("fuel")
    s12, sa1 = float(w[1] * hm.scat[1, 2]), float(np.dot(w, hm.sig_a[:2]))
    f1 = float(np.dot(w, hm.nu_sig_f[:2]))
    for name, v in (("this chain", (f1, hm.nu_sig_f[2], s12, sa1, hm.sig_a[2])),
                    ("EIR", (e.nSf1, e.nSf2, e.S12, e.Sa1, e.Sa2)),
                    ("EIR, Sigma_a2 + 1 %", (e.nSf1, e.nSf2, e.S12, e.Sa1, 1.01 * e.Sa2))):
        r.kv("  " + name, (v[0] + v[1] * v[2] / v[4]) / (v[3] + v[2]), ".5f")
    r.line("meat share of each region in Sigma_a2 (flux x width x Sigma_a):")
    tot = 0.0
    part = []
    for name, i in (("meat", 0), ("clad", 1), ("water", 2), ("extra", 3)):
        c = g.cell_mat == i
        f = float((res["phi"][c, 2] * h[c]).sum())
        part.append((name, f, float(g.mats[i].sig_a[2])))
        tot += f
    r.table(["region", "flux x width", "Sigma_a", "product"],
            [[n, f / part[0][1] * lib["widths"][0], s, f / part[0][1] * lib["widths"][0] * s]
             for n, f, s in part], ["s", ".5f", ".5f", ".6f"])
    r.line("thermal balance of the layers, same unit (1 = meat flux x 1 cm):")
    rows = []
    for name, i in (("meat", 0), ("clad", 1), ("water", 2), ("extra", 3)):
        c = g.cell_mat == i
        f = (res["phi"][c] * h[c][:, None]).sum(axis=0) / part[0][1] * lib["widths"][0]
        m = g.mats[i]
        rows.append([name, f[1] * float(m.scat[1, 2]), f[2] * float(m.sig_a[2]),
                     f[1] * float(m.scat[1, 2]) - f[2] * (float(m.sig_a[2]) + float(m.scat[2, 1]))])
    r.table(["region", "from G2", "absorbed", "leaves the layer"], rows,
            ["s", ".5f", ".5f", "+.5f"])
    r.save("companion/ch16/expected/l_homog3.txt")


# ------------------------------------------------------------------ ourmc
PAT = re.compile(r"k = ([\d.]+) \+- ([\d.]+)")


def read_runs():
    """The runs of two files of the research folder: options, k, standard error, number
    of active histories."""
    out = []
    folder = os.path.join(ROOT, "research", "ch09-montecarlo")
    for name in ("results-cell.txt", "results-core-box-fuels.txt"):
        for line in open(os.path.join(folder, name), encoding="utf-8"):
            m = PAT.search(line)
            if not m:
                continue
            opt = dict(p.split("=") for p in line.split("->")[0].split() if "=" in p)
            out.append({"opt": opt, "k": float(m.group(1)), "s": float(m.group(2)),
                        "N": int(opt["n"]) * int(opt["act"])})
    return out


def tallies():
    """Region and group tallies of the first (20 %) cell run."""
    folder = os.path.join(ROOT, "research", "ch09-montecarlo")
    d = {}
    for line in open(os.path.join(folder, "results-cell.txt"), encoding="utf-8").read().splitlines()[1:13]:
        p = line.split()
        v = {p[i]: float(p[i + 1]) for i in range(2, len(p), 2)}
        d[(p[0], p[1])] = v
    return d


def out_ourmc():
    runs = read_runs()
    t = tallies()
    lib = cell_library()
    w = dict(zip(("meat", "clad", "water", "extra"), lib["widths"]))
    ab = {reg_: t[(reg_, "g3")]["a5"] + t[(reg_, "g3")]["c8"] + t[(reg_, "g3")]["oth"]
          for reg_ in w}
    tot = sum(ab.values())
    r = Report()
    r.line("Our continuous-energy Monte Carlo (research/ch09-montecarlo)")
    cell = runs[0]
    r.kv("cell, active histories", cell["N"], ",d")
    r.kv("k-infinity", f"{cell['k']:.5f} +- {cell['s']:.5f}")
    r.line("thermal absorptions (below 0.625 eV) per source neutron:")
    r.table(["region", "absorbed", "share", "flux/cm vs meat"],
            [[n, ab[n], ab[n] / tot,
              (t[(n, "g3")]["flux"] / w[n]) / (t[("meat", "g3")]["flux"] / w["meat"])] for n in w],
            ["s", ".5f", ".4f", ".4f"])
    ur = t[("meat", "g3")]["a5"] + t[("meat", "g3")]["c8"]
    r.kv("share of uranium alone", ur / tot, ".4f")
    r.line()
    nu = common.nu_at("U-235", 0.0253)
    rows = []
    for x in runs:
        o = x["opt"]
        name = " ".join(f"{a}={b}" for a, b in o.items()
                        if a not in ("n", "act", "skip", "v"))
        if name == "fuel=leu":
            name = "geo=cell fuel=leu"
        # one history gives nu neutrons with probability k/nu, else none
        one = math.sqrt(nu / x["k"] - 1)
        rel = x["s"] / x["k"] * math.sqrt(x["N"])
        rows.append([name, x["N"] / 1e6, x["k"], x["s"], rel, one, rel / one])
    r.kv("nu-bar of U-235 at 0.0253 eV", nu, ".3f")
    r.table(["run", "N/1e6", "k", "std. err.", "R sqrt N", "(a)", "ratio"], rows,
            ["s", ".0f", ".5f", ".5f", ".2f", ".2f", ".2f"])
    r.line("(a) sqrt(nu/k - 1), relative spread of one history that counts only")
    r.line("whether the neutron caused a fission; ratio = (R sqrt N)/(a)")
    cells = [x for x in runs if x["opt"].get("geo", "cell") == "cell"]
    write_csv("diagrams/data/ch16-ourmc.csv", ["N", "s"], [[x["N"], x["s"]] for x in cells])
    r.save("companion/ch16/expected/l_ourmc.txt")


# ----------------------------------------------------------------- fgroup
def out_fgroup():
    import p_data
    lo, hi = reg("ch16.bondarenko_group")
    e, sc, st, du = p_data.band_data(lo, hi, 293.6, 100000)
    s = np.geomspace(10.0, 1.0e5, 81)
    write_csv("diagrams/data/ch16-fgroup.csv", ["s", "f"],
              [[x, model.bondarenko_f(st, sc, du, x)] for x in s])
    t = [1.0e1, 3.0e1, 1.0e2, 3.0e2, 1.0e3, 3.0e3, 1.0e4, 1.0e5]
    write_csv("diagrams/data/ch16-fgroup-table.csv", ["s", "f"],
              [[x, model.bondarenko_f(st, sc, du, x)] for x in t])


# ----------------------------------------------------------------- ladder
def out_ladder():
    import p_data
    e_lo, e_hi, _, _ = reg("ch16.ptable")
    e, sc, st, du = p_data.band_data(e_lo, e_hi)
    n = 900                      # bins; keep the lowest and highest of each
    rows = []
    for c in np.array_split(np.arange(len(e)), n):
        for i in sorted({int(c[np.argmin(st[c])]), int(c[np.argmax(st[c])])}):
            rows.append([e[i], st[i]])
    write_csv("diagrams/data/ch16-ladder.csv", ["E", "st"], rows)
    print("band edges", [float(st.min() * (st.max() / st.min()) ** (i / 4)) for i in range(5)])


# -------------------------------------------------------------------- adf
def out_adf():
    import p_nodal
    fuel_w, gap, hmesh = reg("ch16.get_demo")
    b2 = core_spec()["bperp2"]
    fuel, water = eir("fuel"), eir("water")
    pitch = fuel_w + gap
    regions = []
    for _ in range(3):
        regions += [(water, gap / 2), (fuel, fuel_w), (water, gap / 2)]
    regions.append((water, 3 * pitch))
    ref = p_nodal.m10.fd_solve(regions, h=hmesh, bz2=b2)
    faces = [i * pitch for i in range(7)]
    fv = p_nodal.faces_from_fd(ref, faces)
    scale = 1.0 / max(ref.phi2)
    sel = ref.x < 4.5 * pitch
    write_csv("diagrams/data/ch16-adf-het.csv", ["x", "p"],
              [[x, p * scale] for x, p in zip(ref.x[sel], ref.phi2[sel])])
    rows = []
    for i in range(4):
        c = p_nodal.homog(ref, faces[i], faces[i + 1], b2)
        nd = model.node_from_2g(pitch, c["D1"], c["D2"], c["Sa1"], c["Sa2"], c["S12"],
                                c["nSf1"], c["nSf2"])
        A, Bm, _ = model.half_node_matrices(nd.D, nd.Sig, nd.F, ref.k, pitch)
        jl = -np.array([fv[i][0][1], fv[i][1][1]])
        jr = np.array([fv[i + 1][0][1], fv[i + 1][1][1]])
        pl = np.linalg.solve(Bm, A @ c["pb"] - jl)
        pr = np.linalg.solve(Bm, A @ c["pb"] - jr)
        M = np.linalg.solve(np.diag(nd.D), nd.F / ref.k - nd.Sig)
        lam, V = np.linalg.eig(M)
        B = np.sqrt(lam.astype(complex))
        even = np.linalg.solve(V, (pl + pr) / 2.0) / np.cos(B * pitch / 2)
        odd = np.linalg.solve(V, (pr - pl) / 2.0) / np.sin(B * pitch / 2)
        for y in np.linspace(-pitch / 2, pitch / 2, 41):
            v = V @ (even * np.cos(B * y) + odd * np.sin(B * y))
            if faces[i] + pitch / 2 + y < 4.5 * pitch:
                rows.append([faces[i] + pitch / 2 + y, float(v[1].real) * scale, i + 1])
    for n in range(1, 5):
        write_csv(f"diagrams/data/ch16-adf-hom{n}.csv", ["x", "p"],
                  [[x, p] for x, p, i in rows if i == n])
    f3 = [p for x, p, i in rows if i == 3][-1]
    f4 = [p for x, p, i in rows if i == 4][0]
    print("node 3 right, node 4 left homogeneous:", f3, f4, "het", fv[3][1][0] * scale,
          "ratios", fv[3][1][0] * scale / f3, fv[3][1][0] * scale / f4, "jump", f4 / f3)


PARTS = {"path": out_path, "condense": out_condense, "ourmc": out_ourmc,
         "fgroup": out_fgroup, "ladder": out_ladder, "adf": out_adf}

if __name__ == "__main__":
    for name in sys.argv[1:] or PARTS:
        PARTS[name]()
