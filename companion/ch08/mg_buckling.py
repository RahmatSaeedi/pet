"""Lesson 8-f: multigroup k with leakage, k(B^2), for 34, 4 and 2 groups.

Group constants of the HRR-like mixture collapsed with its infinite-medium
spectrum (finegroup.py); D_g = 1/(3 Sigma_tr,g) in every structure (the
thermal group uses the D_th of WE 8-6). Leakage D_g B^2 is added to the
removal. Bucklings A-151 plus the bare HRR-size box of WE 8-6.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

import finegroup as fgm
import we6_nonleakage
from common import data, mixture, model
from homayoun.report import Report


def constants(fg, groups, Dth, conv="tr"):
    c = fgm.collapse_all(fg, groups)
    if conv == "tr":
        D = 1.0 / (3.0 * c["sig_tr"][:-1])      # D = 1/(3 <Sigma_tr>)
    else:
        D = c["inv_tr"][:-1] / 3.0              # D = <1/(3 Sigma_tr)>
    return c, np.append(D, Dth)


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    mix = mixture()
    fg = fgm.build(mix, T)
    Dth = we6_nonleakage.thermal_D(mix)
    nf = len(fg["edges"]) - 1
    four = data.reg("slowing08.four_group_bounds_eV")
    structs = [("fine", [float(e) for e in fg["edges"]], "tr"),
               ("four", four, "tr"), ("two", [2.0e7, 0.625], "tr"),
               ("four <D>", four, "avg"), ("two <D>", [2.0e7, 0.625], "avg")]
    B2s = list(data.reg("slowing08.buckling_scan_cm2"))
    B2_box = we6_nonleakage.solve()["B2"]
    B2s = sorted(B2s + [B2_box])
    out = []
    for name, b, conv in structs:
        groups = fgm.broad_map(fg["edges"], b)
        c, D = constants(fg, groups, Dth, conv)
        ks = [model.k_with_buckling(c["sig_t"], c["S"], c["nu_sig_f"],
                                    c["chi"], D, B2)[0] for B2 in B2s]
        Bc2 = brentq(lambda x: model.k_with_buckling(
            c["sig_t"], c["S"], c["nu_sig_f"], c["chi"], D, x)[0] - 1.0,
            1e-6, 0.1)
        out.append((name, len(groups), ks, Bc2))
    return nf, B2s, B2_box, out
# [end: solve]


def main():
    nf, B2s, B2_box, out = solve()
    r = Report()
    r.kv("bare HRR-size box buckling (WE 8-6)", B2_box, ".5f", "1/cm2")
    r.line()
    r.line("k(B^2) of the HRR-like mixture; groups include the thermal group")
    r.table(["structure", "G"] + [f"B2={b:.4g}" for b in B2s],
            [[n, g] + ks for n, g, ks, _ in out],
            ["s", "d"] + [".4f"] * len(B2s))
    r.line()
    r.table(["structure", "critical B^2 (1/cm2)"],
            [[n, bc] for n, g, ks, bc in out], ["s", ".5f"])
    r.save("companion/ch08/expected/mg_buckling.txt")


if __name__ == "__main__":
    main()
