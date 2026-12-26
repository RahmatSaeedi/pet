"""Lesson d-branch: capture branching into a ground state and an isomer, and
the I-131 route Te-130 -> Te-131m / Te-131 -> I-131. Output:
expected/l_d_branch.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data


# [start: solve]
def i131_paths(sc):
    """Share of the I-131 atoms that reach iodine through each path, per
    capture: direct Te-131 (1-f), Te-131m beta (f br_b), Te-131m IT then
    Te-131 (f br_it). All three end in I-131; they differ only in TIME."""
    f = sc["fm"]
    return {"Te-131 directly": 1.0 - f, "Te-131m beta": f * sc["br_b"],
            "Te-131m IT, Te-131": f * sc["br_it"]}
# [end: solve]


def main():
    sc = c.te_scenario()
    net = c.te_network(sc)
    n0 = c.te_atoms(sc)
    r = Report()
    r.line("Te-130(n,g): ground state Te-131 (25 min) and isomer Te-131m")
    r.kv("capture rate per Te-130 atom", sc["r130"], ".4e", "1/s")
    r.kv("isomer fraction f", sc["fm"], ".4f")
    r.kv("Te-131m half-life", data.half_life("Te-131m", "h"), ".2f", "h")
    r.kv("Te-131m beta / IT branching", sc["br_b"], ".3f")
    r.line()
    paths = i131_paths(sc)
    for k, v in paths.items():
        r.kv(k, v, ".4f")
    r.kv("sum of the three paths", sum(paths.values()), ".4f")
    r.line()
    t_irr = sc["t_irr"]
    n = net.advance([n0, 0, 0, 0], t_irr, True)
    r.line("Inventory at the end of a 5 d irradiation of 1 g natural TeO2")
    r.kv("Te-130 atoms in the target", n0, ".4e")
    r.kv("I-131 activity at EOB", n[3] * sc["lam_i"] / 1e9, ".4f", "GBq")
    r.kv("Te-131m activity at EOB", n[1] * sc["lam_m"] / 1e9, ".4f", "GBq")
    r.kv("Te-131 activity at EOB", n[2] * sc["lam_g"] / 1e9, ".4f", "GBq")
    pending = n[1] + n[2]
    r.kv("atoms still to become I-131", pending / n[3], ".4f", "x I-131")
    rows = []
    for h in (0, 12, 24, 48, 96, 168):
        z = net.advance(n, h * c.HOUR, False)
        rows.append([h, z[3] * sc["lam_i"] / 1e9, z[1] * sc["lam_m"] / 1e9,
                     z[3] / n[3]])
    r.line()
    r.table(["t h", "A(I-131) GBq", "A(Te-131m) GBq", "N_I / N_I(EOB)"], rows,
            [".0f", ".4f", ".4f", ".4f"])
    r.save("companion/ch25/expected/l_d_branch.txt")


if __name__ == "__main__":
    main()
