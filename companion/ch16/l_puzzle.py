"""The chapter's puzzle: two methods, one shared constant.

The share of the thermal absorptions of the half cell that falls in the meat,
by two independent methods (collision probabilities of Chapter 9 and the
method of characteristics of this chapter), each run twice: once with the
absorption of THICK water (the value printed for the reflector water,
0.0190 1/cm) and once with the absorption of water in the spectrum of this
lattice (0.0151 1/cm). Both methods count the same thing: the whole meat,
uranium and aluminium. A third line, with a flat flux, can be done by hand.
"""
from __future__ import annotations

import numpy as np

from common import cell_geom, cell_library, load, reg
import model
from homayoun.report import Report, write_csv


def thick_constants():
    c9 = load(9, "common")
    d3, sa3 = c9.anl_water_thermal()
    return 1.0 / (3.0 * d3), sa3


def with_thick(lib: dict) -> dict:
    """The same library with the thermal constants of thick water in the two
    regions that hold water."""
    c9 = load(9, "common")
    st_w, sa_w = thick_constants()
    vw, va = c9.extra_vf()
    out = dict(lib)
    for name, st, sa in (
            ("water", st_w, sa_w),
            ("extra", vw * st_w + va * lib["clad"].sig_t[2], vw * sa_w + va * lib["clad"].sig_a[2])):
        m = lib[name]
        st3 = m.sig_t.copy(); scat = m.scat.copy()
        st3[2] = st
        scat[2, 2] = st - sa - (scat[2].sum() - scat[2, 2])
        out[name] = model.mgmat(name, st3, scat, None, None)
    return out


def moc(lib: dict) -> dict:
    g = cell_geom(lib)
    res = model.moc_slab(g, 16, tol=1e-10)
    h = g.widths()
    a = np.zeros(4)
    for c in range(g.n):
        m = g.cell_mat[c]
        a[m] += g.mats[m].sig_a[2] * res["phi"][c, 2] * h[c]
    return {"k": res["k"], "share": a / a.sum()}


def cp(lib: dict) -> dict:
    """Thermal collision probabilities (Chapter 9's solver), source in water."""
    c9 = load(9, "common"); m9 = load(9, "model")
    w = lib["widths"]
    mats = [lib[n] for n in ("meat", "clad", "water", "extra")]
    st = [float(m.sig_t[2]) for m in mats]
    sa = [float(m.sig_a[2]) for m in mats]
    ss = [t - a for t, a in zip(st, sa)]
    nh = c9.other_n()["NH"]; vw, _ = c9.extra_vf()
    _, phi, rg, wsub, _ = m9.slab_cp_flux(w, st, ss, [0.0, 0.0, nh, vw * nh],
                                          reg("ch09.cp_subregions"), reg("ch09.cp_periods"))
    avg = [m9.region_average(phi, rg, wsub, r) for r in range(4)]
    a = np.array([sa[r] * avg[r] * w[r] for r in range(4)])
    return {"share": a / a.sum(), "sa": sa}


def flat(lib: dict) -> dict:
    w = lib["widths"]
    a = np.array([float(lib[n].sig_a[2]) * w[i]
                  for i, n in enumerate(("meat", "clad", "water", "extra"))])
    return {"share": a / a.sum(), "aw": a}


def main():
    lib = cell_library()
    bad = with_thick(lib)
    r = Report()
    r.line("Share of thermal absorptions that falls in the meat, HRR LEU cell")
    rows = []
    out = {}
    for tag, L in (("thick", bad), ("lattice", lib)):
        c, m, f = cp(L), moc(L), flat(L)
        out[tag] = (c, m, f)
        rows.append([tag, float(L["water"].sig_a[2]), c["share"][0], m["share"][0], f["share"][0], m["k"]])
    r.table(["water", "Sigma_a", "coll. prob.", "character.", "flat flux", "MOC k-inf"], rows,
            ["s", ".5f", ".4f", ".4f", ".4f", ".5f"])
    for tag in out:
        r.line(f"shares meat, clad, water, extra ({tag}):")
        for nm, o in zip(("CP  ", "MOC ", "flat"), out[tag]):
            r.line("  " + nm + " " + " ".join(f"{x:.4f}" for x in o["share"]))
    r.line("Sigma_a x width, flat flux (meat, clad, water, extra):")
    for tag in out:
        r.line(f"  {tag:8s}" + " ".join(f"{x:.6f}" for x in out[tag][2]["aw"]))
    r.save("companion/ch16/expected/l_puzzle.txt")
    return out


if __name__ == "__main__":
    main()
