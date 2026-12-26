"""Plot data of the Chapter 15 pictures that need more than a lesson's own
output. Every number comes from the functions the lessons use; nothing new
is computed here.

Writes (diagrams/data/): ch15-absorbers.csv, ch15-diff.csv,
ch15-diff-anl.csv, ch15-sheetflux.csv, ch15-rodpairs.csv, ch15-trapload.csv, ch15-size.csv, ch15-pareto.csv, ch15-check.csv.
"""
from __future__ import annotations

import math

import numpy as np

from common import R, BETA, model, cores, read_row, write_csv
import studies
from lessons_c import alloy, sigma_groups
from lessons_e import rod_sets


def absorbers():
    """Share of each element in the absorption cross section, groups 3 to 5."""
    _, _, _, dens = alloy()
    per, tot = sigma_groups(dens)
    rows = []
    for i, g in enumerate((2, 3, 4)):
        ag = per["Ag-107"][g] + per["Ag-109"][g]
        ind = per["In-113"][g] + per["In-115"][g]
        rows.append([i + 1, 100 * ag / tot[g], 100 * ind / tot[g],
                     100 * per["Cd"][g] / tot[g], tot[g], 1 / tot[g]])
    write_csv("diagrams/data/ch15-absorbers.csv", ["g", "ag", "in", "cd", "sigma", "mfp"], rows)
    return rows


def differential():
    H, delta = cores.c11.axial()
    t = R("hrr_control15.rod_positions_leu")
    W = t["rel_out_pct"][0] / 100
    ht = H + 2 * delta
    norm = model.sin2_fraction(delta + H, ht) - model.sin2_fraction(delta, ht)
    write_csv("diagrams/data/ch15-diff.csv", ["za", "pcm"],
              [[z, W * model.sin2_differential(delta + z, ht) / norm * 1e5]
               for z in np.linspace(0, H, 61)])
    h, rel = t["tip_height_cm"], t["rel_out_pct"]
    steps = []
    for j in reversed(range(len(h) - 1)):           # from the top of the fuel down
        d = (rel[j] - rel[j + 1]) / 100 / (h[j + 1] - h[j]) * 1e5
        steps += [[H - h[j + 1], d], [H - h[j], d]]
    write_csv("diagrams/data/ch15-diff-anl.csv", ["za", "pcm"], steps)


def sheet_flux():
    """Fundamental flux (largest value 1) of the slab without a sheet, with
    one sheet 20 cm from the edge (the 40 cm piece carries the chain), and
    with two sheets 20 cm apart."""
    a = R("ch15.sheet_slab")["a_cm"]
    rows = []
    for x in np.linspace(0, a, 241):
        none = math.sin(math.pi * x / a)
        one = max(0.0, math.sin(math.pi * (x - a / 3) / (2 * a / 3))) if x > a / 3 else 0.0
        two = abs(math.sin(3 * math.pi * x / a))
        rows.append([x, none, one, two])
    write_csv("diagrams/data/ch15-sheetflux.csv", ["x", "none", "one", "two"], rows)


def rod_pairs():
    _, _, _, out = rod_sets()
    order = ["AC", "AB", "AD", "ABC", "ABCD"]
    q = {lab: (w, s, r) for lab, _, w, s, r in out}
    write_csv("diagrams/data/ch15-rodpairs.csv", ["i", "ratio", "w", "s"],
              [[i + 1, q[k][2], -q[k][0] * 1e5, -q[k][1] * 1e5] for i, k in enumerate(order)])


def trap_load():
    cm = cores.benchmark_map()
    s0 = cores.solve(cm)
    f0 = cores.trap_flux(s0)
    rows = []
    for L in R("ch15.trap_loads"):
        s = cores.solve(cm, frozenset(), L)
        rows.append([L, cores.trap_flux(s) / f0, 1 / (1 + L / 0.0498),
                     -model.drho(s0["k"], s["k"]) * 1e5])
    write_csv("diagrams/data/ch15-trapload.csv", ["load", "flux", "fit", "cost"], rows)


def sizes():
    opts = R("ch15.core_options")
    cands = [tuple(opts["compact"]), cores.benchmark_map(), tuple(opts["larger"])]
    rows, par = [], []
    ref = studies.evaluate(cores.benchmark_map())
    for c in cands:
        e = studies.evaluate(c)
        rows.append([e["npos"], e["core"] / 1e12, (e["rho_c"]) * 1e5])
        par.append([e["days"], e["trap"] / ref["trap"], e["rl"]])
    final = ("G G G G G", "G 5 5 5 G", "5 C 25 C 5", "25 45 T 45 25", "5 C 25 C 5",
             "G 5 5 5 G", "G G G G G")
    e = studies.evaluate(final)
    par.append([e["days"], e["trap"] / ref["trap"], e["rl"]])
    write_csv("diagrams/data/ch15-size.csv", ["n", "flux", "rho"], rows)
    write_csv("diagrams/data/ch15-pareto.csv", ["days", "trap", "rl"], par)


def check():
    """Model over reference for the results that have a published partner."""
    t = R("hrr_control15.rod_positions_leu")
    W3 = t["rel_out_pct"][0] / 100
    items = [
        ("four rods", -cores.worth(cores.benchmark_map(), cores.control_positions(
            cores.benchmark_map())) / W3),
        ("SFE-3 swap", None), ("SFE-1 swap", None), ("CFE-1 swap", None),
        ("axial factor, rods 50 %", None),
        ("worth fraction at half depth, sin2", 0.5 / (t["rel_out_pct"][4] / t["rel_out_pct"][0])),
    ]
    cm = cores.benchmark_map()
    k0 = cores.solve(cm)["k"]
    anl = R("hrr_safety11.fresh_substitution_mk")
    sub = []
    for rc, tok, ia in (((2, 3), "0", 2), ((1, 4), "0", 1), ((2, 4), "C0", 0)):
        k = cores.solve(studies.substitute(cm, rc, tok))["k"]
        sub.append(model.drho(k0, k) * 1000 / anl[ia])
    vals = [items[0][1]] + sub + [float(read_row("companion/ch15/expected/l_axial.txt", "50")[4])
                                  / R("hrr_control15.axial_peak_rods50_factor"),
                                  items[5][1]]
    write_csv("diagrams/data/ch15-check.csv", ["i", "pct"],
              [[i + 1, 100 * (v - 1)] for i, v in enumerate(vals)])


def xenon_2d():
    """Worth of equilibrium xenon in this chapter's 2D model: solve with and
    without it (a second geometry for Chapter 14's factor 1.5); the same
    ratio as a ratio of importances (thermal neutron absorbed by xenon over
    new fission neutron); and the published worths of the same core (CEA)."""
    from common import Report, ch14
    cm = cores.benchmark_map()
    ctrl = frozenset(cores.control_positions(cm))
    c14 = ch14()
    nu = 2.4298
    H, d = cores.c11.axial()
    cbar = cores.m11.axial_mean(H, d)
    r = Report()
    r.line("Equilibrium xenon in the 2D model: solved with and without it")
    rows = []
    for lab, rods in (("rods out", frozenset()), ("four rods in", ctrl)):
        mesh = cores.build(cm, rods)
        s = cores.solve(cm, rods)
        n = mesh.n
        sc = cores.flux_scale(s) * cbar
        phi = [s["phi"][:n] * sc, s["phi"][n:] * sc]
        sf = [np.array([mesh.mats[k].sf[g] for k in mesh.imat.ravel()]) for g in (0, 1)]
        fis = sf[0] * phi[0] + sf[1] * phi[1]
        if not rods:                                # xenon of the running core
            dsa = np.where(fis > 0, c14["xe_sat"] * nu * fis / (c14["phix"] + phi[1]), 0.0)
        V = mesh.volumes()
        share = float((dsa * phi[1] * V).sum() / (nu * fis * V).sum())
        mats = []
        for i, k in enumerate(mesh.imat.ravel()):
            m = mesh.mats[k]
            mats.append(cores.m11.add_absorption(m, (0.0, -dsa[i])) if dsa[i] > 0 else m)
        ids = np.arange(n).reshape(mesh.imat.shape)
        k2 = cores.m11.solve(mesh.with_mats(imat=ids, mats=mats), False)["k"]
        w = 1 / s["k"] - 1 / k2
        rows.append([lab, s["k"], k2, share * 1e5, w * 1e5, w / share])
        if not rods:
            sa = cores.solve(cm, rods, adjoint=True)
            p1, p2 = sa["phia"][:n], sa["phia"][n:]
            xa, fv = dsa * phi[1] * V, fis * V
            ratio = float((p2 * xa).sum() / xa.sum() / ((p1 * fv).sum() / fv.sum()))
    r.table(["state", "k with Xe", "k without", "share pcm", "worth pcm", "ratio"], rows,
            ["s", ".5f", ".5f", ".0f", ".0f", ".2f"])
    r.line("same constants and diffusion theory as Chapter 14, other geometry")
    r.line()
    r.kv("importance of a thermal neutron absorbed by xenon / new neutron", ratio, ".2f")
    m = cores.c11.eir_fuel(29.29)
    k29 = float(read_row("companion/ch10/expected/burnup_k.txt", "29.29")[1])
    eta2 = m.nsf[1] / m.sa[1]
    r.kv("fuel cell 29 % burned: nuSf2 / Sa2", eta2, ".3f")
    r.kv("k of a core of that fuel (Ch 10 model)", k29, ".3f")
    r.kv("ratio of the two", eta2 / k29, ".2f")
    r.line()
    r.line("Published for the same core: CEA, TECDOC-233 App. F-5 Table 2 (p. 558)")
    t = R("hrr_control15.cea_xenon_leu")
    r.table(["state", "k without", "k with Xe", "worth pcm", "Ch 14", "Ch 14/CEA"],
            [[lab, a, b, (1 / b - 1 / a) * 1e5, o, o / ((1 / b - 1 / a) * 1e5)]
             for lab, (a, b), o in (("start", t["BOL"], c14["xe_core"] * 1e5),
                                    ("end", t["EOL"], float(read_row(
                                        "companion/ch14/expected/l_coreworth.txt", "EOL")[2])))],
            ["s", ".5f", ".5f", ".0f", ".0f", ".2f"])
    r.save("companion/ch15/expected/l_xenon2d.txt")


def main():
    absorbers()
    differential()
    sheet_flux()
    rod_pairs()
    trap_load()
    sizes()
    check()
    xenon_2d()


if __name__ == "__main__":
    main()
