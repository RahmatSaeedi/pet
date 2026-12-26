"""Lessons 15-e: shutdown reactivity as a physics quantity, interaction of
two black sheets in a slab, rod interaction in the 2D HRR model.

Outputs l_shutdown.txt, l_sheets.txt, l_rods.txt; plot data
diagrams/data/ch15-sheets.csv. All results are teaching results; no
criterion or requirement is implied.
"""
from __future__ import annotations

import itertools

import numpy as np

from common import R, BETA, model, cores, Report, write_csv, read_kv, ch14

LABEL = {(2, 1): "A", (2, 4): "B", (4, 1): "C", (4, 4): "D"}


def rod_sets():
    cm = cores.benchmark_map()
    ctrl = cores.control_positions(cm)
    single = {rc: cores.worth(cm, [rc]) for rc in ctrl}
    out = []
    for n in range(1, 5):
        for comb in itertools.combinations(ctrl, n):
            w = cores.worth(cm, comb)
            s = sum(single[rc] for rc in comb)
            out.append(("".join(LABEL[rc] for rc in comb), comb, w, s, w / s))
    return cm, ctrl, single, out


def main():
    xe = ch14()["xe_core"]               # worth in the core, not the share
    # ---------------------------------------------------------------- shutdown
    k_out, k_in = R("hrr_safety11.rods_bol_keff")[:2]
    r = Report()
    r.line("ANL BOL LEU core, four Ag-In-Cd rods (TECDOC-643 Table 12)")
    r.kv("k rods out, rho", f"{k_out:.5f}, {model.rho(k_out):+.5f}")
    r.kv("k rods in, rho", f"{k_in:.5f}, {model.rho(k_in):+.5f}")
    r.kv("rods in, in dollars", model.rho(k_in) / BETA, ".2f", "$")
    r.kv("rods in, Xe removed (cold clean)", model.rho(k_in) + xe, "+.5f")
    k_cc = 1 / (1 - (model.rho(k_in) + xe))
    r.kv("k of that state", k_cc, ".5f")
    r.kv("source multiplication 1/(1-k), Xe in", 1 / (1 - k_in), ".2f")
    r.kv("source multiplication, cold clean", 1 / (1 - k_cc), ".2f")
    r.line()
    kmc = R("hrr_safety11.mc_fresh_keff")
    smc = R("hrr_safety11.mc_fresh_sigma")
    kdf = R("hrr_safety11.diff_fresh_keff")
    r.line("fresh LEU core (every element fresh; a computational state)")
    r.kv("Monte Carlo k rods out / in", f"{kmc[0]:.5f} / {kmc[1]:.5f} +- {smc[1]:.5f}")
    r.kv("diffusion k rods out / in", f"{kdf[0]:.5f} / {kdf[1]:.5f}")
    r.kv("rho with rods in (MC)", model.rho(kmc[1]), "+.5f")
    r.save("companion/ch15/expected/l_shutdown.txt")

    # ---------------------------------------------------------------- sheets
    sp = R("ch15.sheet_slab")
    a, kinf, m2 = sp["a_cm"], sp["kinf"], sp["L2_cm2"]
    k0 = model.k_slab(a, kinf, m2)
    r = Report()
    r.kv("slab a, k_inf, M^2", f"{a:.0f} cm, {kinf:.2f}, {m2:.0f} cm2")
    r.kv("k without sheets", k0, ".5f")
    r.kv("one sheet at the centre: k", model.k_with_sheets(a, kinf, m2, [a / 2]), ".5f")
    r.kv("one sheet at the centre: worth", model.sheet_worth(a, kinf, m2, [a / 2]), ".5f")
    r.line()
    r.line("two sheets placed symmetrically, separation s (centre at a/2)")
    rows = []
    for s in sp["sep_cm"]:
        x1, x2 = a / 2 - s / 2, a / 2 + s / 2
        w1 = model.sheet_worth(a, kinf, m2, [x1])
        w12 = model.sheet_worth(a, kinf, m2, [x1, x2])
        rows.append([s, max(x1, a - x1), max(x1, s), w1, w12, w12 / (2 * w1)])
    r.table(["s cm", "widest 1 cm", "widest 2 cm", "W one", "W two", "ratio"],
            rows, [".0f", ".1f", ".1f", ".5f", ".5f", ".3f"])
    from scipy.optimize import brentq
    ratio = lambda s: model.interaction_ratio(a, kinf, m2, a / 2 - s / 2, a / 2 + s / 2)
    r.kv("ratio = 1 at s", brentq(lambda s: ratio(s) - 1, 2.0, 15.0, xtol=1e-9), ".2f", "cm")
    r.kv("largest ratio at s = a/3", ratio(a / 3), ".3f")
    r.save("companion/ch15/expected/l_sheets.txt")
    ss = np.linspace(0.5, a - 0.5, 237)
    write_csv("diagrams/data/ch15-sheets.csv", ["s", "ratio"],
              [[s, model.interaction_ratio(a, kinf, m2, a / 2 - s / 2, a / 2 + s / 2)]
               for s in ss])

    # ---------------------------------------------------------------- HRR rods
    cm, ctrl, single, out = rod_sets()
    w4 = out[-1][2]
    r = Report()
    r.line("rods: A = row 3 col 2, B = row 3 col 5, C = row 5 col 2,")
    r.line("D = row 5 col 5 (rows from the top of the map, graphite row 1);")
    r.line("the trap is at the centre of the core, so the four rods are equal")
    r.table(["rods in", "exact worth", "sum of singles", "together/sum"],
            [[lab, w, s, q] for lab, _, w, s, q in out],
            ["s", ".5f", ".5f", ".3f"])
    r.line()
    r.line("one rod left out: worth of the other three")
    anl4 = -R("hrr_safety11.rods_bol_drho_pct")[0] / 100
    rows = []
    for rc in ctrl:
        three = [x for x in ctrl if x != rc]
        w3 = cores.worth(cm, three)
        rows.append([LABEL[rc], w3, w3 / w4, w4 - w3, single[rc], anl4 * w3 / w4])
    r.table(["out", "W three", "W3/W4", "W4 - W3", "W single", "x ANL W4"], rows,
            ["s", ".5f", ".4f", ".5f", ".5f", ".5f"])
    k_out = R("hrr_safety11.rods_bol_keff")[0]
    w3min = max(row[5] for row in rows)          # smallest |worth|: the worst rod out
    r.kv("ANL rods-out rho (BOL)", model.rho(k_out), "+.5f")
    r.kv("rho, worst rod out, scaled", model.rho(k_out) + w3min, "+.5f")
    r.kv("same, cold clean (Xe removed)", model.rho(k_out) + w3min + xe, "+.5f")
    r.save("companion/ch15/expected/l_rods.txt")


if __name__ == "__main__":
    main()
