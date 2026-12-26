"""WE 8-9 (N): how wrong is a group collapse made with the wrong spectrum?

Mixture B: the HRR-like cell with less water (A-148), same uranium. Its
own fine-group constants are exact for it. Broad-group constants are then
collapsed with mixture A's fine spectrum (the base mixture, A-140) instead
of B's own, for broad structures with fewer and fewer groups. The error
in k-infinity of B measures the weighting-spectrum error; with the fine
structure itself the weighting no longer matters.
"""
from __future__ import annotations

import numpy as np

import finegroup as fgm
from common import data, mixture
from homayoun.report import Report

STEPS = [1, 2, 4, 8, 16]


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    fwB = float(data.reg("slowing08.mismatch_water_fraction"))
    fgA = fgm.build(mixture(), T)
    fgB = fgm.build(mixture(fwB), T)
    nfast = len(fgB["edges"]) - 1
    structures = []
    for s in STEPS:
        idx = list(range(0, nfast, s)) + [nfast]
        b = [float(fgB["edges"][i]) for i in idx]
        structures.append(("every %d" % s, b))
    four = data.reg("slowing08.four_group_bounds_eV")
    structures.append(("four-group", four))
    structures.append(("two-group", [2.0e7, 0.625]))
    rows = []
    for name, b in structures:
        groups = fgm.broad_map(fgB["edges"], b)
        own = fgm.collapse_all(fgB, groups)
        wrong = fgm.collapse_all(fgB, groups, weights=fgA["phi"])
        k_own = fgm.k_of(own)[0]
        k_wrong = fgm.k_of(wrong)[0]
        sa1_err = wrong["sig_a"][0] / own["sig_a"][0] - 1.0
        rows.append((name, len(groups), k_own, k_wrong,
                     (k_wrong - k_own) * 1e5, sa1_err))
    return fgA["k_direct"], fgB["k_direct"], fwB, rows
# [end: solve]


def main():
    kA, kB, fwB, rows = solve()
    r = Report()
    r.kv("k-inf of mixture A (base)", kA, ".5f")
    r.kv(f"k-inf of mixture B (water {fwB:g})", kB, ".5f")
    r.line()
    r.line("Mixture B collapsed with its own spectrum and with A's spectrum")
    r.table(["structure", "groups", "k own", "k with A", "dk (1e-5)", "dSa_1"],
            [list(x) for x in rows], ["s", "d", ".5f", ".5f", "+.0f", "+.4f"])
    beta = float(data.reg("hrr.beta_eff"))
    r.line()
    r.line(f"reactivity: drho = dk/(k1 k2); dollars with beta_eff {beta:g}")
    rr = []
    for name, g, ko, kw, d, s in rows:
        if name in ("four-group", "two-group"):
            drho = (kw - ko) / (kw * ko)
            rr.append([name, (kw - ko) / ko * 1e5, drho * 1e5, drho / beta,
                       (kw - ko) / ko / beta])
    r.table(["structure", "dk/k 1e-5", "drho 1e-5", "$ (drho)", "$ (dk/k)"], rr,
            ["s", "+.0f", "+.0f", "+.3f", "+.3f"])
    r.save("companion/ch08/expected/we9_weighting.txt")


if __name__ == "__main__":
    main()
