"""WE 8-10 (G): decision record for the group structure and weighting of the
HRR flux-trap analyses: the evidence numbers, recomputed from WE 8-2, 8-3,
8-5 and 8-9, that the record cites.
"""
from __future__ import annotations

import common  # noqa: F401  (sets sys.path)
from homayoun.report import Report
import we2_resonance
import we3_collapse
import we5_mc
import we9_weighting


# [start: solve]
def solve():
    d2 = we2_resonance.solve()
    nr = (1 - d2["p"]["NR"]) / (1 - d2["p"]["numeric"]) - 1
    wr = (1 - d2["p"]["WR"]) / (1 - d2["p"]["numeric"]) - 1
    fg, true, flat, k_t, k_f, *_ = we3_collapse.solve()
    sa_ratio = flat["sig_a"][0] / true["sig_a"][0]
    kA, kB, fwB, rows9 = we9_weighting.solve()
    dk = {name: d for name, g, ko, kw, d, s in rows9}
    Ec, n, rows5, _ = we5_mc.solve()
    water = rows5[0]
    return [("NR error in 1-p (WE 8-2)", nr, "+.3f"),
            ("WR error in 1-p (WE 8-2)", wr, "+.3f"),
            ("1/E weighting: k error, 1e-5 (WE 8-3)", (k_f - k_t) * 1e5,
             "+.0f"),
            ("1/E weighting: Sigma_a1 ratio (WE 8-3)", sa_ratio, ".2f"),
            ("wrong spectrum, 2 groups: dk, 1e-5 (WE 8-9)", dk["two-group"],
             "+.0f"),
            ("wrong spectrum, 4 groups: dk, 1e-5 (WE 8-9)", dk["four-group"],
             "+.0f"),
            ("wrong spectrum, 18 groups: dk, 1e-5 (WE 8-9)", dk["every 2"],
             "+.0f"),
            ("water: MC age / age theory (WE 8-5)", water[5], ".3f")]
# [end: solve]


def main():
    rows = solve()
    r = Report()
    r.line("Evidence cited by decision record WE 8-10")
    for name, v, spec in rows:
        r.kv(name, v, spec, width=44)
    r.save("companion/ch08/expected/we10_record.txt")


if __name__ == "__main__":
    main()
