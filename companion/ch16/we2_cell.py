"""WE 16-2 (N): Monte Carlo of the HRR plate cell — k-infinity and the
three-group spectrum of each region, with the three-group teaching library
(A-300), checked against the chapter's MOC solution of the same problem.
(The illustrative OpenMC input of the same cell is openmc_platecell.py.)"""
from __future__ import annotations

import numpy as np

from common import cell_geom, cell_library, model, reg
from homayoun.report import Report

NAMES = ["meat", "clad", "water", "extra"]


# [start: solve]
def solve():
    lib = cell_library()
    n, inact, act, seed = reg("ch16.mc_cell")
    g1 = cell_geom(lib, (1, 1, 1, 1))              # one tally cell per region
    mc = model.run_k_delta(g1, n, inact, act, seed)
    k, sk = model.batch_mean(mc.k_coll)
    fl = mc.flux_coll                                # (batches, regions, G)
    mean = fl.mean(axis=0)
    sd = fl.std(axis=0, ddof=1) / np.sqrt(fl.shape[0])
    gm = cell_geom(lib)
    moc = model.moc_slab(gm, 16, tol=1e-10)
    h = gm.widths()
    sel = [gm.cell_mat == m for m in range(4)]
    avg = np.array([(moc["phi"][s] * h[s, None]).sum(axis=0) / h[s].sum()
                    for s in sel])
    return lib, mc, k, sk, mean, sd, moc, avg
# [end: solve]


def main():
    lib, mc, k, sk, mean, sd, moc, avg = solve()
    n, inact, act, seed = reg("ch16.mc_cell")
    r = Report()
    r.line("WE 16-2: Monte Carlo (delta tracking) of the HRR LEU half cell")
    r.kv("histories per generation", n, "d")
    r.kv("inactive / active generations", f"{inact} / {act}")
    r.kv("k-infinity Monte Carlo", k, ".5f")
    r.kv("standard deviation", sk, ".5f")
    r.kv("k-infinity MOC (same library)", moc["k"], ".5f")
    r.kv("MC - MOC in sigma", (k - moc["k"]) / sk, "+.2f")
    r.kv("events per history", mc.events / (n * (inact + act)), ".1f")
    r.kv("real collisions per history", mc.collisions / (n * (inact + act)), ".1f")
    r.line()
    r.line("Region flux per source neutron (collision estimator) and MOC shape")
    rows = []
    norm_mc = mean[0, 2]
    norm_moc = avg[0, 2]
    for m in range(4):
        for gg in range(3):
            rows.append([NAMES[m] if gg == 0 else "", gg + 1, mean[m, gg], sd[m, gg] / mean[m, gg],
                         mean[m, gg] / norm_mc, avg[m, gg] / norm_moc])
    r.table(["region", "g", "phi MC", "R", "MC/meat G3", "MOC/meat G3"], rows,
            ["s", "d", ".4f", ".2e", ".4f", ".4f"])
    sp = mean[0] / mean[0].sum()
    r.kv("meat spectrum G1:G2:G3", ":".join(f"{v:.3f}" for v in sp))
    r.save("companion/ch16/expected/we2_cell.txt")


if __name__ == "__main__":
    main()
