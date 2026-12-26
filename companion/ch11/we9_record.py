"""WE 11-9 (G): decision record: which method for which worth.

For four worth classes (1 cent ... 10 dollars) the program prints: the
histories per Monte Carlo run for a 3-sigma k-difference with the ANL
statistics; the first-order/exact ratio of a localised absorber of that
worth (interpolated from the lesson l_linearity sweep); and the worth in
units of the 3-sigma resolution of the compensation measurement of
WE 11-10. These numbers fill the decision record of the chapter.
"""
from __future__ import annotations

import numpy as np

from common import R, model
from homayoun.report import Report
from l_linearity import solve as lin_solve
from we10_compensation import solve as comp_solve

CLASSES = [("1 cent", 0.01), ("10 cents", 0.1), ("1 dollar", 1.0), ("10 dollars", 10.0)]


# [start: solve]
def solve():
    beta = R("hrr.beta_eff")
    sig = R("hrr_safety11.mc_fresh_sigma")[0]
    n0 = R("hrr_safety11.mc_histories")
    _, _, lin = lin_solve()
    ex = np.array([-t[1] for t in lin])
    ratio = np.array([t[4] for t in lin])
    u = comp_solve()["u_tot"]
    rows = []
    for name, d in CLASSES:
        w = d * beta
        n = model.histories_needed(sig, n0, w, 3.0)
        fo = float(np.interp(w, ex, ratio)) if w <= ex.max() else float("nan")
        rows.append((name, model.pcm(w), n, fo, w / (3 * u)))
    return rows, ex.max()
# [end: solve]


def main():
    rows, wmax = solve()
    r = Report()
    r.table(["class", "pcm", "MC N per run", "first/exact", "x 3 sigma meas"],
            [list(t) for t in rows], ["s", ".1f", ".2e", ".3f", ".2f"])
    r.kv("largest worth in the layer sweep", model.pcm(wmax), ".0f", "pcm")
    r.save("companion/ch11/expected/we9_record.txt")


if __name__ == "__main__":
    main()
